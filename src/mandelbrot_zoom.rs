//! Endless Mandelbrot zoom.
//!
//! Every cell iterates `z = z² + c`, expressed as its difference from one
//! reference orbit. Only that orbit needs arbitrary precision, and its
//! precision grows with depth, so the zoom has no fixed floor.

use std::thread;

use num_bigint::BigInt;
use num_traits::{ToPrimitive, Zero};

const START_SCALE: f64 = 1.4;
/// Squared escape radius.
const BAILOUT: f64 = 65536.0;
const ZERO_EXP: i64 = -(1 << 40);
/// Reference values below 2^TINY_EXP keep a separate exponent.
const TINY_EXP: i64 = -400;
/// Squared mantissa range a difference may reach before it is renormalized.
const MIN_SIZE: f64 = 1e-180;
const MAX_SIZE: f64 = 1e180;
/// How much faster the centre closes on its target than the view shrinks.
const GLIDE: f64 = 2.4;
/// Fractional bits kept beyond the current cell spacing.
const GUARD_BITS: i64 = 96;
/// Neighbouring cells must differ by this many iterations to count as detail.
const MIN_CONTRAST: f64 = 1.0;
/// log2 of the error allowed, relative to `2Zδ`, when a skip drops `δ²`.
const SKIP_TOLERANCE: f64 = -53.0;

fn pow2(exp: i64) -> f64 {
    if exp < -1022 {
        0.0
    } else if exp > 1023 {
        f64::INFINITY
    } else {
        f64::from_bits(((exp + 1023) as u64) << 52)
    }
}

fn exponent(value: f64) -> i64 {
    ((value.to_bits() >> 52) & 0x7ff) as i64 - 1023
}

/// `value * 2^exp` without overflowing or underflowing part-way.
fn scaled(value: f64, exp: i64) -> f64 {
    if value == 0.0 {
        return 0.0;
    }
    let exp = exp.clamp(-2200, 2200);
    let half = exp / 2;
    value * pow2(half) * pow2(exp - half)
}

/// Complex number with an unbounded exponent: `(re + i·im) · 2^exp`.
#[derive(Clone, Copy, Debug)]
struct Ext {
    re: f64,
    im: f64,
    exp: i64,
}

impl Ext {
    const ZERO: Ext = Ext {
        re: 0.0,
        im: 0.0,
        exp: ZERO_EXP,
    };

    /// Normalizes the larger component into `[1, 2)`.
    fn new(re: f64, im: f64, exp: i64) -> Ext {
        let size = re.abs().max(im.abs());
        if size == 0.0 || !size.is_finite() {
            return Ext::ZERO;
        }
        let shift = exponent(size);
        let factor = pow2(-shift);
        Ext {
            re: re * factor,
            im: im * factor,
            exp: exp + shift,
        }
    }

    fn add(self, other: Ext) -> Ext {
        let (large, small) = if self.exp >= other.exp {
            (self, other)
        } else {
            (other, self)
        };
        let shift = small.exp - large.exp;
        if shift < -128 {
            return large;
        }
        let factor = pow2(shift);
        Ext::new(
            large.re + small.re * factor,
            large.im + small.im * factor,
            large.exp,
        )
    }

    fn mul(self, other: Ext) -> Ext {
        Ext::new(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
            self.exp + other.exp,
        )
    }

    fn smaller_than(self, other: Ext) -> bool {
        let shift = self.exp - other.exp;
        if shift.abs() > 2 {
            return shift < 0;
        }
        (self.re * self.re + self.im * self.im) * pow2(2 * shift)
            < other.re * other.re + other.im * other.im
    }

    fn value(self) -> (f64, f64) {
        (scaled(self.re, self.exp), scaled(self.im, self.exp))
    }

    fn log2_abs(self) -> f64 {
        self.re.hypot(self.im).log2() + self.exp as f64
    }
}

/// `log2(2^a - 2^b)`, or `-inf` when that is not positive.
fn log2_sub(a: f64, b: f64) -> f64 {
    if b >= a {
        f64::NEG_INFINITY
    } else {
        a + (-(b - a).exp2()).ln_1p() / std::f64::consts::LN_2
    }
}

/// One reference orbit value. `exp` is zero unless the value is tiny.
#[derive(Clone, Copy)]
struct Ref {
    re: f64,
    im: f64,
    exp: i64,
}

fn approx(number: &BigInt, prec: u64) -> Ext {
    let extra = number.bits().saturating_sub(63);
    let top = (number >> extra).to_f64().unwrap_or(0.0);
    Ext::new(top, 0.0, extra as i64 - prec as i64)
}

fn to_big(mantissa: f64, exp: i64, prec: u64) -> BigInt {
    let number = BigInt::from((mantissa * pow2(52)) as i64);
    let shift = exp - 52 + prec as i64;
    if shift >= 0 {
        number << shift as u64
    } else {
        number >> (-shift) as u64
    }
}

/// Orbit of `c` in fixed point with `prec` fractional bits.
struct Orbit {
    c: (BigInt, BigInt),
    z: (BigInt, BigInt),
    prec: u64,
    points: Vec<Ref>,
    escaped: bool,
}

impl Orbit {
    fn new(c: (BigInt, BigInt), prec: u64) -> Orbit {
        Orbit {
            c,
            z: (BigInt::zero(), BigInt::zero()),
            prec,
            points: vec![Ref {
                re: 0.0,
                im: 0.0,
                exp: ZERO_EXP,
            }],
            escaped: false,
        }
    }

    /// Iterates until the orbit escapes or holds `iterations` steps.
    fn extend(&mut self, iterations: usize) {
        while !self.escaped && self.points.len() <= iterations {
            let (re, im) = &self.z;
            let next_re = ((re * re - im * im) >> self.prec) + &self.c.0;
            let next_im = ((re * im) >> (self.prec - 1)) + &self.c.1;
            self.z = (next_re, next_im);
            let im = approx(&self.z.1, self.prec);
            let value = approx(&self.z.0, self.prec).add(Ext::new(0.0, im.re, im.exp));
            let point = if value.exp > TINY_EXP {
                let (re, im) = value.value();
                Ref { re, im, exp: 0 }
            } else {
                Ref {
                    re: value.re,
                    im: value.im,
                    exp: value.exp,
                }
            };
            self.escaped = point.exp == 0 && point.re * point.re + point.im * point.im > BAILOUT;
            self.points.push(point);
        }
    }
}

/// A cell's difference from the reference orbit, held as a plain `f64` pair
/// in units of `2^exp` so the inner loop needs no exponent arithmetic.
struct Delta {
    re: f64,
    im: f64,
    exp: i64,
    /// `2^exp`, or zero once that is too small to matter.
    unit: f64,
    dc_re: f64,
    dc_im: f64,
}

impl Delta {
    fn load(value: Ext, dc: Ext) -> Delta {
        // Stay within range of dc so the rescaled dc cannot overflow.
        let exp = value.exp.max(dc.exp - 200);
        let shift = value.exp - exp;
        Delta {
            re: scaled(value.re, shift),
            im: scaled(value.im, shift),
            exp,
            unit: pow2(exp),
            dc_re: scaled(dc.re, dc.exp - exp),
            dc_im: scaled(dc.im, dc.exp - exp),
        }
    }

    fn ext(&self) -> Ext {
        Ext::new(self.re, self.im, self.exp)
    }
}

/// `len` reference iterations collapsed to `δ ↦ a·δ + b·dc`, accurate while
/// `|δ| < radius · 2^radius_exp`.
#[derive(Clone, Copy)]
struct Skip {
    a: Ext,
    b: Ext,
    log_radius: f64,
    radius: f64,
    radius_exp: i64,
    len: usize,
}

impl Skip {
    fn new(a: Ext, b: Ext, log_radius: f64, len: usize) -> Skip {
        let (log_radius, radius, radius_exp) = if log_radius.is_finite() {
            let whole = log_radius.floor();
            (log_radius, (log_radius - whole).exp2(), whole as i64)
        } else {
            (f64::NEG_INFINITY, 0.0, 0)
        };
        Skip {
            a,
            b,
            log_radius,
            radius,
            radius_exp,
            len,
        }
    }

    /// This skip followed by `next`, valid for every `|dc| <= 2^log_dc`.
    fn then(&self, next: &Skip, log_dc: f64) -> Skip {
        let limit = log2_sub(next.log_radius, self.b.log2_abs() + log_dc) - self.a.log2_abs();
        let log_radius = if self.log_radius.is_finite() {
            self.log_radius.min(limit)
        } else {
            f64::NEG_INFINITY
        };
        Skip::new(
            next.a.mul(self.a),
            next.a.mul(self.b).add(next.b),
            log_radius,
            self.len + next.len,
        )
    }

    fn holds(&self, delta: &Delta) -> bool {
        let size = delta.re * delta.re + delta.im * delta.im;
        if size >= MIN_SIZE {
            return scaled(size, 2 * (delta.exp - self.radius_exp)) < self.radius * self.radius;
        }
        // Squaring a tiny mantissa can underflow, so normalize first.
        let delta = delta.ext();
        let size = delta.re * delta.re + delta.im * delta.im;
        scaled(size, 2 * (delta.exp - self.radius_exp)) < self.radius * self.radius
    }
}

/// Bilinear approximation of the reference orbit: level `l` holds skips of
/// `2^l` iterations starting at orbit index `1 + j·2^l`, so a cell whose `δ`
/// is still small jumps over long runs where `δ²` does not matter.
struct Skips {
    levels: Vec<Vec<Skip>>,
}

impl Skips {
    fn new(points: &[Ref], log_dc: f64) -> Skips {
        let last = points.len() - 1;
        let single = (1..last)
            .map(|index| {
                let point = points[index];
                let z = Ext::new(point.re, point.im, point.exp);
                Skip::new(
                    Ext::new(2.0 * point.re, 2.0 * point.im, point.exp),
                    Ext::new(1.0, 0.0, 0),
                    SKIP_TOLERANCE + 1.0 + z.log2_abs(),
                    1,
                )
            })
            .collect();
        let mut levels: Vec<Vec<Skip>> = vec![single];
        while let Some(below) = levels.last().filter(|below| below.len() > 1) {
            let next = below
                .chunks(2)
                .map(|pair| match pair {
                    [first, second] => first.then(second, log_dc),
                    _ => pair[0],
                })
                .collect();
            levels.push(next);
        }
        Skips { levels }
    }

    /// The longest valid skip from orbit `index` that fits in `room` steps.
    fn find(&self, index: usize, delta: &Delta, room: usize) -> Option<&Skip> {
        let start = index.checked_sub(1)?;
        let mut best = None;
        // A longer skip from the same start never has a larger radius.
        for (level, skips) in self.levels.iter().enumerate().skip(1) {
            if start & ((1 << level) - 1) != 0 {
                break;
            }
            match skips.get(start >> level) {
                Some(skip) if skip.len <= room && skip.holds(delta) => best = Some(skip),
                _ => break,
            }
        }
        best
    }
}

/// Smooth escape iteration of the point `dc` away from the reference, or
/// `None` if it stays bounded for `max_iter` steps.
fn escape_time(points: &[Ref], skips: &Skips, dc: Ext, max_iter: usize) -> Option<f64> {
    let last = points.len() - 1;
    let mut delta = Delta::load(Ext::ZERO, dc);
    let mut index = 0;
    let mut step = 0;
    while step < max_iter {
        if let Some(skip) = skips.find(index, &delta, max_iter - step) {
            let old = delta.ext();
            delta = Delta::load(skip.a.mul(old).add(skip.b.mul(dc)), dc);
            index += skip.len;
            step += skip.len;
        } else {
            // δ' = 2Zδ + δ² + dc
            let point = points[index];
            if point.exp == 0 {
                let (re, im) = (delta.re, delta.im);
                delta.re = 2.0 * (point.re * re - point.im * im)
                    + delta.unit * (re * re - im * im)
                    + delta.dc_re;
                delta.im = 2.0 * (point.re * im + point.im * re)
                    + delta.unit * 2.0 * re * im
                    + delta.dc_im;
                let size = delta.re * delta.re + delta.im * delta.im;
                if !(MIN_SIZE..=MAX_SIZE).contains(&size) {
                    delta = Delta::load(delta.ext(), dc);
                }
            } else {
                let old = delta.ext();
                let twice = Ext::new(2.0 * point.re, 2.0 * point.im, point.exp);
                delta = Delta::load(twice.mul(old).add(old.mul(old)).add(dc), dc);
            }
            index += 1;
            step += 1;
        }

        // z = Z + δ. Restart from the orbit's beginning with δ = z whenever z
        // is the smaller of the two, or the reference orbit has run out.
        let point = points[index];
        let rebase = if point.exp == 0 {
            let (dr, di) = (delta.re * delta.unit, delta.im * delta.unit);
            let (zr, zi) = (point.re + dr, point.im + di);
            let size = zr * zr + zi * zi;
            if size > BAILOUT {
                return Some(step as f64 + 1.0 - (0.5 * size.ln()).log2());
            }
            (size < dr * dr + di * di || index == last).then(|| Ext::new(zr, zi, 0))
        } else {
            let old = delta.ext();
            let z = Ext::new(point.re, point.im, point.exp).add(old);
            let (zr, zi) = z.value();
            let size = zr * zr + zi * zi;
            if size > BAILOUT {
                return Some(step as f64 + 1.0 - (0.5 * size.ln()).log2());
            }
            (z.smaller_than(old) || index == last).then_some(z)
        };
        if let Some(z) = rebase {
            delta = Delta::load(z, dc);
            index = 0;
        }
    }
    None
}

/// A zoom that never ends: the view keeps shrinking around a centre that
/// drifts toward nearby boundary detail.
pub struct Zoom {
    orbit: Orbit,
    /// View centre minus the reference point.
    offset: Ext,
    /// Doublings of magnification since the start.
    depth: f64,
    next_pick: f64,
    max_iter: usize,
    /// Smoothed escape counts mapped to the darkest and brightest shades.
    tone: Option<(f64, f64)>,
    random: u64,
}

impl Zoom {
    pub fn new(seed: u64) -> Zoom {
        let prec = 128u64;
        // Start centred on -0.5, with the whole set in view.
        let half = BigInt::from(1) << (prec - 1);
        Zoom {
            orbit: Orbit::new((-half, BigInt::zero()), prec),
            offset: Ext::ZERO,
            depth: 0.0,
            next_pick: 0.0,
            max_iter: 256,
            tone: None,
            random: seed | 1,
        }
    }

    pub fn depth(&self) -> f64 {
        self.depth
    }

    fn scale(&self) -> Ext {
        let whole = self.depth.floor();
        Ext::new(
            START_SCALE * (whole - self.depth).exp2(),
            0.0,
            -(whole as i64),
        )
    }

    /// Zooms in by `doublings` and returns one luminance per cell, row by row.
    pub fn advance(&mut self, doublings: f64, width: usize, rows: usize) -> Vec<f64> {
        self.depth += doublings;
        let glide = (-GLIDE * doublings).exp2();
        self.offset = Ext::new(
            self.offset.re * glide,
            self.offset.im * glide,
            self.offset.exp,
        );
        if width == 0 || rows == 0 {
            return Vec::new();
        }
        let counts = self.escape_counts(width, rows);

        let mut sorted: Vec<f64> = counts.iter().copied().filter(|c| !c.is_nan()).collect();
        if sorted.is_empty() {
            // Nothing escaped, so the iteration limit is the likely culprit.
            self.max_iter *= 2;
            return vec![0.0; counts.len()];
        }
        sorted.sort_by(f64::total_cmp);
        let low = sorted[(sorted.len() - 1) * 10 / 100];
        let high = sorted[(sorted.len() - 1) * 95 / 100].max(low + 1.0);
        self.max_iter = (2.0 * high) as usize + 256;

        let keep = (-1.5 * doublings).exp2();
        let (low, high) = match self.tone {
            Some((old_low, old_high)) => (
                low + (old_low - low) * keep,
                high + (old_high - high) * keep,
            ),
            None => (low, high),
        };
        self.tone = Some((low, high));
        let range = (high - low).max(1.0).ln_1p();
        let frame = counts
            .iter()
            .map(|&count| {
                if count.is_nan() {
                    0.0
                } else {
                    let relief = ((count - low).max(0.0).ln_1p() / range).min(1.0);
                    relief.powi(2)
                }
            })
            .collect();

        if self.depth >= self.next_pick {
            if let Some((col, row)) = self.pick(&counts, width, rows) {
                self.retarget(crate::cell_center(col, row, width, rows));
            }
            self.next_pick = self.depth + 1.0;
        }
        frame
    }

    /// Skips over the current orbit that hold for every cell on screen.
    fn skips(&self, width: usize, rows: usize) -> Skips {
        let (scale, offset) = (self.scale(), self.offset);
        // |dc| is convex in screen position, so a corner cell has the largest.
        let log_dc = [(0, 0), (width - 1, 0), (0, rows - 1), (width - 1, rows - 1)]
            .into_iter()
            .map(|(col, row)| {
                let (x, y) = crate::cell_center(col, row, width, rows);
                offset
                    .add(Ext::new(scale.re * x, scale.re * y, scale.exp))
                    .log2_abs()
            })
            .fold(f64::NEG_INFINITY, f64::max);
        // A cell's orbit index never exceeds its step count.
        let reachable = self.orbit.points.len().min(self.max_iter + 1);
        Skips::new(&self.orbit.points[..reachable], log_dc)
    }

    /// Escape count per cell, `NAN` where the point stays bounded.
    fn escape_counts(&mut self, width: usize, rows: usize) -> Vec<f64> {
        self.orbit.extend(self.max_iter);
        let skips = &self.skips(width, rows);
        let (points, max_iter) = (&self.orbit.points[..], self.max_iter);
        let (scale, offset) = (self.scale(), self.offset);
        let mut counts = vec![f64::NAN; width * rows];
        let workers = thread::available_parallelism().map_or(1, usize::from);
        let band = rows.div_ceil(workers.min(rows));
        thread::scope(|scope| {
            for (index, chunk) in counts.chunks_mut(band * width).enumerate() {
                scope.spawn(move || {
                    for (cell, count) in chunk.iter_mut().enumerate() {
                        let (col, row) = (cell % width, index * band + cell / width);
                        let (x, y) = crate::cell_center(col, row, width, rows);
                        let dc = offset.add(Ext::new(scale.re * x, scale.re * y, scale.exp));
                        if let Some(steps) = escape_time(points, skips, dc, max_iter) {
                            *count = steps;
                        }
                    }
                });
            }
        });
        counts
    }

    /// Chooses the next point to close in on: a cell whose neighbours differ,
    /// so the boundary runs through it, taken from the cheaper end of those
    /// cells so the iteration count grows slowly with depth.
    fn pick(&mut self, counts: &[f64], width: usize, rows: usize) -> Option<(usize, usize)> {
        let margin = |length: usize| (length * 15 / 100).max(1);
        let mut detailed = Vec::new();
        let mut sharpest: Option<(f64, usize, usize)> = None;
        for row in margin(rows)..rows.saturating_sub(margin(rows)) {
            for col in margin(width)..width.saturating_sub(margin(width)) {
                let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
                for near_row in row - 1..=row + 1 {
                    for near_col in col - 1..=col + 1 {
                        // NAN poisons both bounds, which rejects cells touching the interior.
                        let count = counts[near_row * width + near_col];
                        low = if count.is_nan() {
                            count
                        } else {
                            low.min(count)
                        };
                        high = if count.is_nan() {
                            count
                        } else {
                            high.max(count)
                        };
                    }
                }
                let contrast = high - low;
                if contrast >= MIN_CONTRAST {
                    detailed.push((counts[row * width + col], col, row));
                }
                if contrast > sharpest.map_or(0.0, |best| best.0) {
                    sharpest = Some((contrast, col, row));
                }
            }
        }
        if detailed.is_empty() {
            return sharpest.map(|(_, col, row)| (col, row));
        }
        detailed.sort_by(|a, b| a.0.total_cmp(&b.0));
        let rank = (0.25 + 0.25 * self.next_random()) * detailed.len() as f64;
        let (_, col, row) = detailed[rank as usize];
        Some((col, row))
    }

    fn next_random(&mut self) -> f64 {
        self.random ^= self.random << 13;
        self.random ^= self.random >> 7;
        self.random ^= self.random << 17;
        (self.random >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Moves the reference point to screen position `(x, y)` at a precision
    /// fit for the current depth. The view itself does not move.
    fn retarget(&mut self, (x, y): (f64, f64)) {
        let scale = self.scale();
        let shift = Ext::new(scale.re * x, scale.re * y, scale.exp);
        let moved = self.offset.add(shift);
        let wanted = ((GUARD_BITS - scale.exp).max(0) as u64).next_multiple_of(64);
        let prec = wanted.max(self.orbit.prec);
        let grow = prec - self.orbit.prec;
        let c = (
            (&self.orbit.c.0 << grow) + to_big(moved.re, moved.exp, prec),
            (&self.orbit.c.1 << grow) + to_big(moved.im, moved.exp, prec),
        );
        self.orbit = Orbit::new(c, prec);
        self.offset = Ext::new(-shift.re, -shift.im, shift.exp);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn direct(cx: f64, cy: f64, max_iter: usize) -> Option<f64> {
        let (mut zx, mut zy) = (0.0f64, 0.0f64);
        for step in 1..=max_iter {
            (zx, zy) = (zx * zx - zy * zy + cx, 2.0 * zx * zy + cy);
            let size = zx * zx + zy * zy;
            if size > BAILOUT {
                return Some(step as f64 + 1.0 - (0.5 * size.ln()).log2());
            }
        }
        None
    }

    fn orbit_at(re: f64, im: f64, steps: usize) -> Orbit {
        let prec = 192;
        let re = Ext::new(re, 0.0, 0);
        let im = Ext::new(im, 0.0, 0);
        let c = (to_big(re.re, re.exp, prec), to_big(im.re, im.exp, prec));
        let mut orbit = Orbit::new(c, prec);
        orbit.extend(steps);
        orbit
    }

    #[test]
    fn matches_direct_iteration_at_shallow_depth() {
        // One escaping, one bounded, and one all-zero reference orbit.
        for (re, im) in [(-0.75, 0.25), (-0.125, 0.75), (0.0, 0.0)] {
            let orbit = orbit_at(re, im, 300);
            // Every dc below is under 4 in size.
            let skips = Skips::new(&orbit.points, 2.0);
            for step in 0..400 {
                let (x, y) = (
                    -2.0 + 0.011 * f64::from(step),
                    0.9 - 0.004 * f64::from(step),
                );
                let ours = escape_time(&orbit.points, &skips, Ext::new(x - re, y - im, 0), 300);
                match (ours, direct(x, y, 300)) {
                    (Some(a), Some(b)) => assert!((a - b).abs() < 1e-6, "({x}, {y}): {a} vs {b}"),
                    (None, None) => {}
                    other => panic!("({x}, {y}): {other:?}"),
                }
            }
        }
    }

    fn levels(frame: &[f64]) -> usize {
        let mut seen = [0; 10];
        for &value in frame {
            seen[(value.clamp(0.0, 1.0) * 9.0).round() as usize] += 1;
        }
        seen.iter().filter(|&&count| count >= 8).count()
    }

    /// Compares cells against iterating each one alone at full precision.
    fn assert_matches_full_precision(zoom: &mut Zoom, width: usize, rows: usize) {
        zoom.orbit.extend(zoom.max_iter);
        let skips = zoom.skips(width, rows);
        let (scale, prec) = (zoom.scale(), zoom.orbit.prec);
        let mut escaped = 0;
        for cell in (0..width * rows).step_by(37) {
            let (x, y) = crate::cell_center(cell % width, cell / width, width, rows);
            let dc = zoom
                .offset
                .add(Ext::new(scale.re * x, scale.re * y, scale.exp));
            let c = (
                &zoom.orbit.c.0 + to_big(dc.re, dc.exp, prec),
                &zoom.orbit.c.1 + to_big(dc.im, dc.exp, prec),
            );
            let mut alone = Orbit::new(c, prec);
            alone.extend(zoom.max_iter);
            let expected = alone.escaped.then(|| {
                let end = alone.points[alone.points.len() - 1];
                let size = end.re * end.re + end.im * end.im;
                alone.points.len() as f64 - (0.5 * size.ln()).log2()
            });
            match (
                escape_time(&zoom.orbit.points, &skips, dc, zoom.max_iter),
                expected,
            ) {
                (Some(a), Some(b)) => {
                    assert!((a - b).abs() < 1e-3, "cell {cell}: {a} vs {b}");
                    escaped += 1;
                }
                (None, None) => {}
                other => panic!("cell {cell}: {other:?}"),
            }
        }
        assert!(escaped >= 10);
    }

    #[test]
    fn zoom_keeps_detail_and_accuracy_beyond_f64_range() {
        let (width, rows) = (48, 16);
        let mut zoom = Zoom::new(7);
        // 2^-1074 is the smallest f64, so 1150 doublings is well past it.
        for step in 1..=2300 {
            let frame = zoom.advance(0.5, width, rows);
            assert_eq!(frame.len(), width * rows);
            assert!(levels(&frame) >= 4, "flat frame at depth {}", zoom.depth());
            if step % 575 == 0 {
                assert_matches_full_precision(&mut zoom, width, rows);
            }
        }
        assert_eq!(zoom.depth(), 1150.0);
        assert!(zoom.orbit.prec > 1150);
        // Steering toward cheap boundary points keeps the cost growing slowly.
        assert!(zoom.max_iter < 50_000, "max_iter {}", zoom.max_iter);
    }

    #[test]
    fn standing_still_redraws_the_same_view() {
        let mut zoom = Zoom::new(3);
        for _ in 0..40 {
            zoom.advance(0.25, 40, 12);
        }
        let depth = zoom.depth();
        let first = zoom.advance(0.0, 40, 12);
        let second = zoom.advance(0.0, 40, 12);
        assert_eq!(zoom.depth(), depth);
        assert_eq!(first, second);
        assert!(zoom.advance(0.0, 0, 0).is_empty());
    }
}
