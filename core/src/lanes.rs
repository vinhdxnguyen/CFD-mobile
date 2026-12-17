//! Lane arithmetic for the kernels' inner loops: the same code runs on one
//! value at a time, or on a 128-bit vector (four f32 or two f64) where
//! WebAssembly SIMD is built in. `WideF` and `WideD` name the widest type of
//! the build; a loop runs on them first and finishes its last cells on plain
//! f32 or f64.
//!
//! Every operation is the IEEE one, lane by lane, so a loop gives the same
//! bits whichever width it runs on.

use core::ops::{Add, Div, Mul, Sub};

/// Single precision lanes.
pub trait Vf: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> {
    const LANES: usize;
    fn splat(x: f32) -> Self;
    fn sqrt(self) -> Self;
    unsafe fn load(p: *const f32) -> Self;
    unsafe fn store(self, p: *mut f32);
}

/// Double precision lanes.
pub trait Vd: Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self> {
    const LANES: usize;
    fn splat(x: f64) -> Self;
    fn sqrt(self) -> Self;
    fn abs(self) -> Self;
    fn neg(self) -> Self;
    /// Lane by lane: x where a >= b, y elsewhere (also where they do not compare).
    fn pick_ge(a: Self, b: Self, x: Self, y: Self) -> Self;
    /// Lane by lane: x where a < b, y elsewhere (also where they do not compare).
    fn pick_lt(a: Self, b: Self, x: Self, y: Self) -> Self;
    /// Lane by lane: x where it is larger than self, else self (a NaN in x is ignored).
    fn max_of(self, x: Self) -> Self;
    /// The largest lane.
    fn hmax(self) -> f64;
    /// The last lane.
    fn last(self) -> f64;
    /// acc plus the lanes, added one after the other.
    fn add_to(self, acc: f64) -> f64;
    /// The lanes of cur moved up by one, with the last lane of prev in front.
    fn carry(prev: Self, cur: Self) -> Self;
    unsafe fn load(p: *const f64) -> Self;
    /// Load single precision values and widen them.
    unsafe fn load_f32(p: *const f32) -> Self;
    unsafe fn store(self, p: *mut f64);
}

impl Vf for f32 {
    const LANES: usize = 1;
    #[inline(always)]
    fn splat(x: f32) -> f32 {
        x
    }
    #[inline(always)]
    fn sqrt(self) -> f32 {
        f32::sqrt(self)
    }
    #[inline(always)]
    unsafe fn load(p: *const f32) -> f32 {
        *p
    }
    #[inline(always)]
    unsafe fn store(self, p: *mut f32) {
        *p = self;
    }
}

impl Vd for f64 {
    const LANES: usize = 1;
    #[inline(always)]
    fn splat(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn sqrt(self) -> f64 {
        f64::sqrt(self)
    }
    #[inline(always)]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
    #[inline(always)]
    fn neg(self) -> f64 {
        -self
    }
    #[inline(always)]
    fn pick_ge(a: f64, b: f64, x: f64, y: f64) -> f64 {
        if a >= b {
            x
        } else {
            y
        }
    }
    #[inline(always)]
    fn pick_lt(a: f64, b: f64, x: f64, y: f64) -> f64 {
        if a < b {
            x
        } else {
            y
        }
    }
    #[inline(always)]
    fn max_of(self, x: f64) -> f64 {
        if self < x {
            x
        } else {
            self
        }
    }
    #[inline(always)]
    fn hmax(self) -> f64 {
        self
    }
    #[inline(always)]
    fn last(self) -> f64 {
        self
    }
    #[inline(always)]
    fn add_to(self, acc: f64) -> f64 {
        acc + self
    }
    #[inline(always)]
    fn carry(prev: f64, _cur: f64) -> f64 {
        prev
    }
    #[inline(always)]
    unsafe fn load(p: *const f64) -> f64 {
        *p
    }
    #[inline(always)]
    unsafe fn load_f32(p: *const f32) -> f64 {
        *p as f64
    }
    #[inline(always)]
    unsafe fn store(self, p: *mut f64) {
        *p = self;
    }
}

#[cfg(target_feature = "simd128")]
mod simd {
    use super::{Vd, Vf};
    use core::arch::wasm32::*;
    use core::ops::{Add, Div, Mul, Sub};

    /// Four f32.
    #[derive(Clone, Copy)]
    pub struct F4(pub v128);

    /// Two f64.
    #[derive(Clone, Copy)]
    pub struct D2(pub v128);

    macro_rules! arith {
        ($t:ident, $add:ident, $sub:ident, $mul:ident, $div:ident) => {
            impl Add for $t {
                type Output = $t;
                #[inline(always)]
                fn add(self, o: $t) -> $t {
                    $t($add(self.0, o.0))
                }
            }
            impl Sub for $t {
                type Output = $t;
                #[inline(always)]
                fn sub(self, o: $t) -> $t {
                    $t($sub(self.0, o.0))
                }
            }
            impl Mul for $t {
                type Output = $t;
                #[inline(always)]
                fn mul(self, o: $t) -> $t {
                    $t($mul(self.0, o.0))
                }
            }
            impl Div for $t {
                type Output = $t;
                #[inline(always)]
                fn div(self, o: $t) -> $t {
                    $t($div(self.0, o.0))
                }
            }
        };
    }
    arith!(F4, f32x4_add, f32x4_sub, f32x4_mul, f32x4_div);
    arith!(D2, f64x2_add, f64x2_sub, f64x2_mul, f64x2_div);

    impl Vf for F4 {
        const LANES: usize = 4;
        #[inline(always)]
        fn splat(x: f32) -> F4 {
            F4(f32x4_splat(x))
        }
        #[inline(always)]
        fn sqrt(self) -> F4 {
            F4(f32x4_sqrt(self.0))
        }
        #[inline(always)]
        unsafe fn load(p: *const f32) -> F4 {
            F4(v128_load(p as *const v128))
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f32) {
            v128_store(p as *mut v128, self.0)
        }
    }

    impl Vd for D2 {
        const LANES: usize = 2;
        #[inline(always)]
        fn splat(x: f64) -> D2 {
            D2(f64x2_splat(x))
        }
        #[inline(always)]
        fn sqrt(self) -> D2 {
            D2(f64x2_sqrt(self.0))
        }
        #[inline(always)]
        fn abs(self) -> D2 {
            D2(f64x2_abs(self.0))
        }
        #[inline(always)]
        fn neg(self) -> D2 {
            D2(f64x2_neg(self.0))
        }
        #[inline(always)]
        fn pick_ge(a: D2, b: D2, x: D2, y: D2) -> D2 {
            D2(v128_bitselect(x.0, y.0, f64x2_ge(a.0, b.0)))
        }
        #[inline(always)]
        fn pick_lt(a: D2, b: D2, x: D2, y: D2) -> D2 {
            D2(v128_bitselect(x.0, y.0, f64x2_lt(a.0, b.0)))
        }
        #[inline(always)]
        fn max_of(self, x: D2) -> D2 {
            D2(v128_bitselect(x.0, self.0, f64x2_lt(self.0, x.0)))
        }
        #[inline(always)]
        fn hmax(self) -> f64 {
            let (a, b) = (f64x2_extract_lane::<0>(self.0), f64x2_extract_lane::<1>(self.0));
            if a < b {
                b
            } else {
                a
            }
        }
        #[inline(always)]
        fn last(self) -> f64 {
            f64x2_extract_lane::<1>(self.0)
        }
        #[inline(always)]
        fn add_to(self, acc: f64) -> f64 {
            acc + f64x2_extract_lane::<0>(self.0) + f64x2_extract_lane::<1>(self.0)
        }
        #[inline(always)]
        fn carry(prev: D2, cur: D2) -> D2 {
            D2(i64x2_shuffle::<1, 2>(prev.0, cur.0))
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> D2 {
            D2(v128_load(p as *const v128))
        }
        #[inline(always)]
        unsafe fn load_f32(p: *const f32) -> D2 {
            D2(f64x2_promote_low_f32x4(v128_load64_zero(p as *const u64)))
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            v128_store(p as *mut v128, self.0)
        }
    }
}

#[cfg(target_feature = "simd128")]
pub use simd::{D2, F4};

#[cfg(target_feature = "simd128")]
pub type WideF = F4;
#[cfg(not(target_feature = "simd128"))]
pub type WideF = f32;

#[cfg(target_feature = "simd128")]
pub type WideD = D2;
#[cfg(not(target_feature = "simd128"))]
pub type WideD = f64;
