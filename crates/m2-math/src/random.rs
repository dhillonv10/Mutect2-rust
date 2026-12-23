//! Exact port of `java.util.Random` (48-bit linear congruential generator) and of the GATK global
//! generator (`Utils.getRandomGenerator()` / `Utils.resetRandomGenerator()`).

use std::cell::RefCell;

const MULTIPLIER: u64 = 0x5DEECE66D;
const ADDEND: u64 = 0xB;
const MASK: u64 = (1 << 48) - 1;

/// `Utils.GATK_RANDOM_SEED`
pub const GATK_RANDOM_SEED: i64 = 47382911;

/// Bit-exact equivalent of `java.util.Random` (the legacy algorithms, which `java.util.Random` still
/// uses in Java 17+ for the methods ported here).
#[derive(Clone, Debug)]
pub struct JavaRandom {
    seed: u64,
    next_next_gaussian: f64,
    have_next_next_gaussian: bool,
}

impl JavaRandom {
    /// `new Random(seed)`
    pub fn new(seed: i64) -> Self {
        JavaRandom { seed: (seed as u64 ^ MULTIPLIER) & MASK, next_next_gaussian: 0.0, have_next_next_gaussian: false }
    }

    /// A generator seeded like the GATK global one (`new Random(GATK_RANDOM_SEED)`).
    pub fn gatk() -> Self {
        Self::new(GATK_RANDOM_SEED)
    }

    /// `Random.setSeed(seed)`
    pub fn set_seed(&mut self, seed: i64) {
        self.seed = (seed as u64 ^ MULTIPLIER) & MASK;
        self.have_next_next_gaussian = false;
    }

    /// `Random.next(bits)`
    #[inline]
    pub fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        (self.seed >> (48 - bits)) as i64 as i32
    }

    /// `Random.nextInt()`
    #[inline]
    pub fn next_int(&mut self) -> i32 {
        self.next(32)
    }

    /// `Random.nextInt(bound)`; `bound` must be positive (Java throws IllegalArgumentException otherwise).
    pub fn next_int_bound(&mut self, bound: i32) -> i32 {
        assert!(bound > 0, "bound must be positive");
        let mut r = self.next(31);
        let m = bound.wrapping_sub(1);
        if bound & m == 0 {
            // power of two
            ((bound as i64).wrapping_mul(r as i64) >> 31) as i32
        } else {
            let mut u = r;
            loop {
                r = u % bound;
                if u.wrapping_sub(r).wrapping_add(m) >= 0 {
                    break;
                }
                u = self.next(31);
            }
            r
        }
    }

    /// `Random.nextLong()`
    pub fn next_long(&mut self) -> i64 {
        let hi = self.next(32) as i64;
        let lo = self.next(32) as i64;
        (hi << 32).wrapping_add(lo)
    }

    /// `Random.nextBoolean()`
    pub fn next_boolean(&mut self) -> bool {
        self.next(1) != 0
    }

    /// `Random.nextDouble()`
    pub fn next_double(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        let lo = self.next(27) as i64;
        (hi + lo) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// `Random.nextFloat()`
    pub fn next_float(&mut self) -> f32 {
        self.next(24) as f32 / (1 << 24) as f32
    }

    /// `Random.nextGaussian()` (legacy polar method kept by `java.util.Random`). Java evaluates the
    /// log/sqrt with `StrictMath`; this port uses the platform libm, so values may differ in the last ulp.
    pub fn next_gaussian(&mut self) -> f64 {
        if self.have_next_next_gaussian {
            self.have_next_next_gaussian = false;
            return self.next_next_gaussian;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let multiplier = (-2.0 * s.ln() / s).sqrt();
                self.next_next_gaussian = v2 * multiplier;
                self.have_next_next_gaussian = true;
                return v1 * multiplier;
            }
        }
    }
}

thread_local! {
    static GATK_RANDOM: RefCell<JavaRandom> = RefCell::new(JavaRandom::gatk());
}

/// `Utils.getRandomGenerator()`: run `f` with the global GATK generator. GATK's generator is a JVM-wide
/// static; here it is thread-local (Mutect2's engine uses it from a single thread). Callers that need a
/// generator shared across threads should own a [`JavaRandom`] instead.
pub fn with_random_generator<R>(f: impl FnOnce(&mut JavaRandom) -> R) -> R {
    GATK_RANDOM.with(|r| f(&mut r.borrow_mut()))
}

/// `Utils.resetRandomGenerator()` (only the `java.util.Random` part; the commons-math `Well19937c`
/// based `RandomDataGenerator` is not used by Mutect2 and is not ported).
pub fn reset_random_generator() {
    GATK_RANDOM.with(|r| r.borrow_mut().set_seed(GATK_RANDOM_SEED));
}
