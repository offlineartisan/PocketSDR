//! Pure-Rust scalar port of PocketSDR v0.23 core GNSS SDR kernels (`std` only).
//!
//! Covers:
//! - Regime A (exact integer / fixed-point, 0 LSB):
//!   `sdr_gen_code` (GPS/QZSS/SBAS L1CA PRNs 1..=210), `sdr_res_code`,
//!   `sdr_mix_carr`, `SdrLpf::new` / `SdrLpf::apply` (9-tap Q13 symmetric FIR).
//! - Regime B (IEEE-754 `f32`/`cpx32` portable scalar):
//!   `sdr_corr_std` / `sdr_corr_std2`, `sdr_gen_code_fft`, `sdr_corr_fft`,
//!   `sdr_search_code` / `sdr_search_code_dft`, plus acquisition helpers
//!   (`sdr_dop_bins`, `sdr_corr_max`, `sdr_fine_dop`).
//!
//! FFT backend: self-contained pure-Rust mixed-radix Stockham autosort `f32`
//! complex DFT (radices 8, 5, 4, 3, 2 plus generic odd-prime fallback) with
//! `f64`-computed twiddle tables, zero external crates.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

pub const SDR_N_CODES: usize = 10;
pub const SDR_MAX_CORR: usize = 6 + 101;
pub const SDR_CSCALE: f32 = 1.0_f32 / 11.2_f32;
pub const PI: f64 = 3.1415926535897932;

pub const SDR_FFT_FORWARD: i32 = 0;
pub const SDR_FFT_BACKWARD: i32 = 1;

const NTBL: usize = 256;
const MIX_F32_CHUNK: usize = 4096;
const MIX_CORR_CHUNK: usize = 4096;
const DOP_STEP: f64 = 0.5;

const LPF_N_TAP: usize = 9;
const LPF_HIST_SIZE: usize = 16;
const LPF_HIST_MASK: usize = LPF_HIST_SIZE - 1;
const LPF_H_SHIFT: i32 = 13;
const LPF_N_CHUNK: usize = 1024;

const CHIP: [i8; 2] = [1, -1];

/// GPS/QZSS/SBAS L1 C/A G2 delays for PRN 1..=210 (verbatim from `sdr_code.c`).
const L1CA_G2_DELAY: [u16; 210] = [
    5, 6, 7, 8, 17, 18, 139, 140, 141, 251, 252, 254, 255, 256, 257, // 1..15
    258, 469, 470, 471, 472, 473, 474, 509, 512, 513, 514, 515, 516, 859, 860, // 16..30
    861, 862, 863, 950, 947, 948, 950, 67, 103, 91, 19, 679, 225, 625, 946, // 31..45
    638, 161, 1001, 554, 280, 710, 709, 775, 864, 558, 220, 397, 55, 898, 759, // 46..60
    367, 299, 1018, 729, 695, 780, 801, 788, 732, 34, 320, 327, 389, 407, 525, // 61..75
    405, 221, 761, 260, 326, 955, 653, 699, 422, 188, 438, 959, 539, 879, 677, // 76..90
    586, 153, 792, 814, 446, 264, 1015, 278, 536, 819, 156, 957, 159, 712, 885, // 91..105
    461, 248, 713, 126, 807, 279, 122, 197, 693, 632, 771, 467, 647, 203, 145, // 106..120
    175, 52, 21, 237, 235, 886, 657, 634, 762, 355, 1012, 176, 603, 130, 359, // 121..135
    595, 68, 386, 797, 456, 499, 883, 307, 127, 211, 121, 118, 163, 628, 853, // 136..150
    484, 289, 811, 202, 1021, 463, 568, 904, 670, 230, 911, 684, 309, 644, 932, // 151..165
    12, 314, 891, 212, 185, 675, 503, 150, 395, 345, 846, 798, 992, 357, 995, // 166..180
    877, 112, 144, 476, 193, 109, 445, 291, 87, 399, 292, 901, 339, 208, 711, // 181..195
    189, 263, 537, 663, 942, 173, 900, 30, 500, 935, 556, 373, 85, 652, 310, // 196..210
];

/// Packed 8-bit complex sample: low nibble signed 4-bit I, high nibble signed 4-bit Q.
pub type SdrCpx8 = u8;

/// Interleaved 16-bit complex sample `{ I, Q }` (`i8`).
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SdrCpx16 {
    pub i: i8,
    pub q: i8,
}

/// Single-precision interleaved complex sample `[re, im]`.
pub type SdrCpx = [f32; 2];

/// IF data buffer matching `sdr_buff_t`.
#[derive(Clone, Debug)]
pub struct SdrBuff {
    pub data: Vec<SdrCpx8>,
    pub iq: i32,
}

impl SdrBuff {
    pub fn new(n: usize, iq: i32) -> Self {
        Self {
            data: vec![0; n],
            iq,
        }
    }

    pub fn from_bytes(data: Vec<SdrCpx8>, iq: i32) -> Self {
        Self { data, iq }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.data.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }
}

/// 9-tap symmetric Q13 FIR low-pass filter matching `sdr_lpf_t`.
#[derive(Clone, Debug)]
pub struct SdrLpf {
    h: [i32; LPF_HIST_SIZE],
    i_hist: [i32; LPF_HIST_SIZE],
    q_hist: [i32; LPF_HIST_SIZE],
    pos: usize,
}

impl SdrLpf {
    /// Creates a new 9-tap Hamming-windowed sinc LPF (`fc` cutoff, `fs` sample rate).
    pub fn new(fc: f64, fs: f64) -> Option<Self> {
        if fc <= 0.0 || fs <= 0.0 || fc >= fs * 0.5 {
            return None;
        }
        let fc_n = fc / fs;
        let mut hf = [0.0_f64; LPF_N_TAP];
        let mut sum = 0.0_f64;
        for (i, slot) in hf.iter_mut().enumerate() {
            let t = i as f64 - (LPF_N_TAP - 1) as f64 / 2.0;
            let s = if t == 0.0 {
                2.0 * fc_n
            } else {
                (2.0 * PI * fc_n * t).sin() / (PI * t)
            };
            let w = 0.54 - 0.46 * (2.0 * PI * i as f64 / (LPF_N_TAP - 1) as f64).cos();
            let v = s * w;
            *slot = v;
            sum += v;
        }
        let mut h = [0_i32; LPF_HIST_SIZE];
        let scale = (1_i32 << LPF_H_SHIFT) as f64;
        for i in 0..LPF_N_TAP {
            let v = (scale * hf[i] / sum + 0.5).floor() as i32;
            h[i] = v.clamp(-32768, 32767) as i16 as i32;
        }
        Some(Self {
            h,
            i_hist: [0; LPF_HIST_SIZE],
            q_hist: [0; LPF_HIST_SIZE],
            pos: 0,
        })
    }

    /// Resets circular history state without recomputing coefficients.
    pub fn reset(&mut self) {
        self.i_hist = [0; LPF_HIST_SIZE];
        self.q_hist = [0; LPF_HIST_SIZE];
        self.pos = 0;
    }

    /// Applies the 9-tap Q13 LPF in-place to packed `cpx8` samples (Regime A, 0 LSB).
    pub fn apply(&mut self, data: &mut [SdrCpx8]) {
        let mut i_buf = [0_i32; LPF_N_CHUNK + LPF_N_TAP];
        let mut q_buf = [0_i32; LPF_N_CHUNK + LPF_N_TAP];
        let hist = LPF_N_TAP - 1;
        let round = 1_i32 << (LPF_H_SHIFT - 1);

        let mut offset = 0usize;
        while offset < data.len() {
            let n = (data.len() - offset).min(LPF_N_CHUNK);
            let chunk = &mut data[offset..offset + n];

            for i in 0..hist {
                let j = self.pos.wrapping_sub(hist).wrapping_add(i) & LPF_HIST_MASK;
                i_buf[i] = self.i_hist[j];
                q_buf[i] = self.q_hist[j];
            }
            for i in 0..n {
                i_buf[hist + i] = sdr_cpx8_i(chunk[i]) as i32;
                q_buf[hist + i] = sdr_cpx8_q(chunk[i]) as i32;
            }
            #[cfg(feature = "rattle")]
            let handled = crate::rattle_bridge::try_lpf_9tap(&i_buf, &q_buf, &self.h, chunk, n);
            #[cfg(not(feature = "rattle"))]
            let handled = false;
            if !handled {
                let h0 = self.h[0];
                let h1 = self.h[1];
                let h2 = self.h[2];
                let h3 = self.h[3];
                let h4 = self.h[4];
                let ib = &i_buf[..n + 8];
                let qb = &q_buf[..n + 8];
                for i in 0..n {
                    let ai = h4 * ib[i + 4]
                        + h0 * (ib[i] + ib[i + 8])
                        + h1 * (ib[i + 1] + ib[i + 7])
                        + h2 * (ib[i + 2] + ib[i + 6])
                        + h3 * (ib[i + 3] + ib[i + 5]);
                    let aq = h4 * qb[i + 4]
                        + h0 * (qb[i] + qb[i + 8])
                        + h1 * (qb[i + 1] + qb[i + 7])
                        + h2 * (qb[i + 2] + qb[i + 6])
                        + h3 * (qb[i + 3] + qb[i + 5]);
                    let out_i = ((ai + round) >> LPF_H_SHIFT).clamp(-7, 7) as i8;
                    let out_q = ((aq + round) >> LPF_H_SHIFT).clamp(-7, 7) as i8;
                    chunk[i] = sdr_cpx8(out_i, out_q);
                }
            }
            let start = n.saturating_sub(hist);
            for i in start..n {
                let j = (self.pos + i) & LPF_HIST_MASK;
                self.i_hist[j] = i_buf[hist + i];
                self.q_hist[j] = q_buf[hist + i];
            }
            self.pos = (self.pos + n) & LPF_HIST_MASK;
            offset += n;
        }
    }
}

/// Convenience wrapper matching C `sdr_lpf_new`.
#[inline]
pub fn sdr_lpf_new(fc: f64, fs: f64) -> Option<SdrLpf> {
    SdrLpf::new(fc, fs)
}

/// Convenience wrapper matching C `sdr_lpf_apply`.
#[inline]
pub fn sdr_lpf_apply(lpf: &mut SdrLpf, data: &mut [SdrCpx8]) {
    lpf.apply(data);
}

#[inline]
pub fn sdr_cpx8(re: i8, im: i8) -> SdrCpx8 {
    let q = (im << 4) as u8;
    let i = (((re << 4) >> 4) as u8) & 0x0F;
    q | i
}

#[inline]
pub fn sdr_cpx8_i(x: SdrCpx8) -> i8 {
    ((x as i8) << 4) >> 4
}

#[inline]
pub fn sdr_cpx8_q(x: SdrCpx8) -> i8 {
    (x as i8) >> 4
}

#[inline]
pub fn sdr_cpx_abs(cpx: SdrCpx) -> f32 {
    (cpx[0] * cpx[0] + cpx[1] * cpx[1]).sqrt()
}

/// Complex array multiplication: `c[i] = a[i] * b[i] * s`.
#[inline]
pub fn sdr_cpx_mul(a: &[SdrCpx], b: &[SdrCpx], n: usize, s: f32, c: &mut [SdrCpx]) {
    #[cfg(feature = "rattle")]
    {
        if crate::rattle_bridge::try_cpx_mul_scale(
            a[..n].as_flattened(),
            b[..n].as_flattened(),
            n,
            s,
            c[..n].as_flattened_mut(),
        ) {
            return;
        }
    }
    let aa = &a[..n];
    let bb = &b[..n];
    let cc = &mut c[..n];
    for ((ca, cb), dst) in aa.iter().zip(bb.iter()).zip(cc.iter_mut()) {
        let re = (ca[0] * cb[0] - ca[1] * cb[1]) * s;
        let im = (ca[0] * cb[1] + ca[1] * cb[0]) * s;
        dst[0] = re;
        dst[1] = im;
    }
}

struct MixTables {
    mix_tbl: Box<[SdrCpx16]>,
    mix_tbl_b: Box<[SdrCpx16]>,
}

fn mix_tables() -> &'static MixTables {
    static TABLES: OnceLock<MixTables> = OnceLock::new();
    TABLES.get_or_init(|| {
        let mut mix_tbl = vec![SdrCpx16::default(); NTBL * 256];
        let mut mix_tbl_b = vec![SdrCpx16::default(); NTBL * 256];
        let cscale = SDR_CSCALE as f64;
        for i in 0..NTBL {
            let ang = -2.0 * PI * i as f64 / NTBL as f64;
            let carr_i = ((ang.cos() / cscale) + 0.5).floor() as i8;
            let carr_q = ((ang.sin() / cscale) + 0.5).floor() as i8;
            let ci = carr_i as i32;
            let cq = carr_q as i32;
            for j in 0..256usize {
                let b = j as u8;
                let di = sdr_cpx8_i(b) as i32;
                let dq = sdr_cpx8_q(b) as i32;
                let re = (di * ci - dq * cq) as i8;
                let im = (di * cq + dq * ci) as i8;
                let idx = (j << 8) + i;
                mix_tbl[idx] = SdrCpx16 { i: re, q: im };
                mix_tbl_b[idx] = SdrCpx16 {
                    i: re ^ (0x80_u8 as i8),
                    q: im ^ (0x80_u8 as i8),
                };
            }
        }
        MixTables {
            mix_tbl: mix_tbl.into_boxed_slice(),
            mix_tbl_b: mix_tbl_b.into_boxed_slice(),
        }
    })
}

/// Initializes carrier-mixing LUTs (idempotent; also called lazily on first use).
pub fn sdr_func_init() {
    let _ = mix_tables();
}

#[inline]
fn sdr_xor_bits(x: u32) -> u8 {
    (x.count_ones() & 1) as u8
}

fn lfsr(n: usize, mut r: u32, tap: u32, width: u32) -> Vec<i8> {
    let mut code = vec![0_i8; n];
    let shift = width - 1;
    for c in &mut code {
        *c = CHIP[(r & 1) as usize];
        r = ((sdr_xor_bits(r & tap) as u32) << shift) | (r >> 1);
    }
    code
}

/// Generates primary spreading code matching `sdr_gen_code`.
/// Currently implements `"L1CA"` (PRNs `1..=210`, length 1023, Regime A exact).
pub fn sdr_gen_code(sig: &str, prn: i32) -> Option<Vec<i8>> {
    if !sig.eq_ignore_ascii_case("L1CA") {
        return None;
    }
    if !(1..=210).contains(&prn) {
        return None;
    }
    let n = 1023usize;
    let g1 = lfsr(n, 0x3FF, 0x081, 10);
    let g2 = lfsr(n, 0x3FF, 0x197, 10);
    let delay = L1CA_G2_DELAY[(prn - 1) as usize] as usize;
    let mut out = vec![0_i8; n];
    for i in 0..n {
        let j = (i + n - delay) % n;
        out[i] = g1[i] * g2[j];
    }
    Some(out)
}

/// Resamples and zero-pads spreading code into `code_res` (length `n + nz`, Regime A).
pub fn sdr_res_code(
    code_i: &[i8],
    code_q: Option<&[i8]>,
    len_code: usize,
    t: f64,
    coff: f64,
    fs: f64,
    n: usize,
    nz: usize,
    code_res: &mut [SdrCpx16],
) {
    debug_assert!(code_res.len() >= n + nz);
    debug_assert!(code_i.len() >= len_code);
    let dx = len_code as f64 / t / fs;
    for slot in &mut code_res[..n + nz] {
        *slot = SdrCpx16 { i: 0, q: 0 };
    }
    let len_i = len_code as i32;
    for i in 0..n {
        let j = (((coff * fs + i as f64) * dx) as i32 % len_i) as usize;
        let ci = code_i[j];
        let cq = match code_q {
            Some(q) => q[j],
            None => ci,
        };
        code_res[i] = SdrCpx16 { i: ci, q: cq };
    }
}

/// Builds 10-slice fractional code bank and prefix sums matching `gen_oracle.c`.
pub fn build_code_banks(
    code: &[i8],
    len_code: usize,
    t: f64,
    fs: f64,
    n: usize,
) -> (Vec<i8>, Vec<i32>) {
    let mut banks = vec![0_i8; n * SDR_N_CODES];
    let mut csums = vec![0_i32; (n + 1) * SDR_N_CODES];
    let mut tmp = vec![SdrCpx16::default(); n];
    for k in 0..SDR_N_CODES {
        let coff = -(k as f64) / fs / SDR_N_CODES as f64;
        sdr_res_code(code, None, len_code, t, coff, fs, n, 0, &mut tmp);
        let p = &mut banks[k * n..(k + 1) * n];
        for s in 0..n {
            p[s] = tmp[s].i;
        }
        let cs = &mut csums[k * (n + 1)..(k + 1) * (n + 1)];
        cs[0] = 0;
        for s in 0..n {
            cs[s + 1] = cs[s] + p[s] as i32;
        }
    }
    (banks, csums)
}

#[inline]
fn mix_carr_p(
    data: &[SdrCpx8],
    ix: usize,
    n: usize,
    mut p: u32,
    s: u32,
    biased: bool,
    out: &mut [SdrCpx16],
) {
    let tables = mix_tables();
    let tbl = if biased {
        &tables.mix_tbl_b
    } else {
        &tables.mix_tbl
    };
    let src = &data[ix..ix + n];
    let dst = &mut out[..n];
    for i in 0..n {
        let idx = ((src[i] as usize) << 8) + ((p >> 24) as usize);
        dst[i] = tbl[idx];
        p = p.wrapping_add(s);
    }
}

#[inline]
fn mix_carr_inner(buff: &SdrBuff, ix: usize, n: usize, phi: f64, step: f64, iq: &mut [SdrCpx16]) {
    let scale = ((1_u32 << 24) as f64) * (NTBL as f64);
    let p = ((phi - phi.floor()) * scale) as u32;
    let s = ((step * scale) as i32) as u32;
    mix_carr_p(&buff.data, ix, n, p, s, false, iq);
}

/// Mixes IF carrier to `cpx8` IF data producing `cpx16` (Regime A, 0 LSB).
pub fn sdr_mix_carr(
    buff: &SdrBuff,
    ix: usize,
    n: usize,
    fs: f64,
    fc: f64,
    phi: f64,
    iq: &mut [SdrCpx16],
) {
    let step = fc / fs;
    if ix + n <= buff.data.len() {
        mix_carr_inner(buff, ix, n, phi, step, &mut iq[..n]);
    } else {
        let m = buff.data.len() - ix;
        mix_carr_inner(buff, ix, m, phi, step, &mut iq[..m]);
        mix_carr_inner(buff, 0, n - m, phi + step * m as f64, step, &mut iq[m..n]);
    }
}

#[inline]
fn cvt_cpx16(iq: &[SdrCpx16], cpx: &mut [SdrCpx]) {
    for (dst, src) in cpx.iter_mut().zip(iq.iter()) {
        dst[0] = src.i as f32 * SDR_CSCALE;
        dst[1] = src.q as f32 * SDR_CSCALE;
    }
}

fn mix_carr_f32(buff: &SdrBuff, ix: usize, n: usize, phi: f64, step: f64, cpx: &mut [SdrCpx]) {
    let mut iq = [SdrCpx16::default(); MIX_F32_CHUNK];
    let scale = ((1_u32 << 24) as f64) * (NTBL as f64);
    let p = ((phi - phi.floor()) * scale) as u32;
    let s = ((step * scale) as i32) as u32;
    let mut i = 0usize;
    while i < n {
        let m = MIX_F32_CHUNK.min(n - i);
        mix_carr_p(
            &buff.data,
            ix + i,
            m,
            p.wrapping_add(s.wrapping_mul(i as u32)),
            s,
            false,
            &mut iq[..m],
        );
        cvt_cpx16(&iq[..m], &mut cpx[i..i + m]);
        i += m;
    }
}

#[inline]
fn dot_iq_code_acc(iq: &[SdrCpx16], code: &[i8], n: usize, sum_i: &mut i32, sum_q: &mut i32) {
    #[cfg(feature = "rattle")]
    {
        let mut acc = [*sum_i, *sum_q];
        let iq_bytes = unsafe { std::slice::from_raw_parts(iq.as_ptr().cast::<u8>(), 2 * n) };
        if crate::rattle_bridge::try_dot_iq_code(iq_bytes, &code[..n], n, &mut acc) {
            *sum_i = acc[0];
            *sum_q = acc[1];
            return;
        }
    }
    let iq_s = &iq[..n];
    let c_s = &code[..n];
    let mut si = [0_i32; 8];
    let mut sq = [0_i32; 8];
    let mut k = 0usize;
    while k + 8 <= n {
        for l in 0..8 {
            let c = c_s[k + l] as i32;
            si[l] = si[l].wrapping_add(((iq_s[k + l].i as u8 as i32) - 128).wrapping_mul(c));
            sq[l] = sq[l].wrapping_add(((iq_s[k + l].q as u8 as i32) - 128).wrapping_mul(c));
        }
        k += 8;
    }
    let mut acc_i = (*sum_i)
        .wrapping_add(si[0])
        .wrapping_add(si[1])
        .wrapping_add(si[2])
        .wrapping_add(si[3])
        .wrapping_add(si[4])
        .wrapping_add(si[5])
        .wrapping_add(si[6])
        .wrapping_add(si[7]);
    let mut acc_q = (*sum_q)
        .wrapping_add(sq[0])
        .wrapping_add(sq[1])
        .wrapping_add(sq[2])
        .wrapping_add(sq[3])
        .wrapping_add(sq[4])
        .wrapping_add(sq[5])
        .wrapping_add(sq[6])
        .wrapping_add(sq[7]);
    while k < n {
        let c = c_s[k] as i32;
        acc_i = acc_i.wrapping_add(((iq_s[k].i as u8 as i32) - 128).wrapping_mul(c));
        acc_q = acc_q.wrapping_add(((iq_s[k].q as u8 as i32) - 128).wrapping_mul(c));
        k += 1;
    }
    *sum_i = acc_i;
    *sum_q = acc_q;
}

#[inline]
fn dot_iq_code2_acc(
    iq: &[SdrCpx16],
    code_i: &[i8],
    code_q: &[i8],
    n: usize,
    s_ii: &mut i32,
    s_iq: &mut i32,
    s_qi: &mut i32,
    s_qq: &mut i32,
) {
    let mut a_ii = *s_ii;
    let mut a_iq = *s_iq;
    let mut a_qi = *s_qi;
    let mut a_qq = *s_qq;
    for k in 0..n {
        let di = iq[k].i as u8 as i32 - 128;
        let dq = iq[k].q as u8 as i32 - 128;
        let ci = code_i[k] as i32;
        let cq = code_q[k] as i32;
        a_ii += di * ci;
        a_iq += dq * ci;
        a_qi += di * cq;
        a_qq += dq * cq;
    }
    *s_ii = a_ii;
    *s_iq = a_iq;
    *s_qi = a_qi;
    *s_qq = a_qq;
}

/// Standard multi-tap correlator with separate wrap-around banks (`sdr_corr_std2`).
#[allow(clippy::too_many_arguments)]
pub fn sdr_corr_std2(
    buff: &SdrBuff,
    ix: usize,
    n_samp: usize,
    fs: f64,
    fc: f64,
    phi: f64,
    code: &[i8],
    code_q: Option<&[i8]>,
    code2: Option<&[i8]>,
    code2_q: Option<&[i8]>,
    scale: i32,
    coff: f64,
    pos: &[f64],
    pol: i32,
    corr: &mut [SdrCpx],
    c_split: &mut [SdrCpx; 2],
) {
    let n = pos.len();
    debug_assert!(n <= SDR_MAX_CORR);
    debug_assert!(corr.len() >= n);

    let mut iq = [SdrCpx16::default(); MIX_CORR_CHUNK];
    let mut corr1 = [[0.0_f32; 2]; SDR_MAX_CORR];
    let mut corr2 = [[0.0_f32; 2]; SDR_MAX_CORR];
    let mut s1_i = [0_i32; SDR_MAX_CORR];
    let mut s1_q = [0_i32; SDR_MAX_CORR];
    let mut s2_i = [0_i32; SDR_MAX_CORR];
    let mut s2_q = [0_i32; SDR_MAX_CORR];
    let mut q1_i = [0_i32; SDR_MAX_CORR];
    let mut q1_q = [0_i32; SDR_MAX_CORR];
    let mut q2_i = [0_i32; SDR_MAX_CORR];
    let mut q2_q = [0_i32; SDR_MAX_CORR];
    let mut slice_off = [0usize; SDR_MAX_CORR];
    let mut js = [0usize; SDR_MAX_CORR];

    let cscale = SDR_CSCALE / scale as f32;
    let lscale = ((1_u32 << 24) as f64) * (NTBL as f64);
    let p0 = ((phi - phi.floor()) * lscale) as u32;
    let sp = ((fc / fs * lscale) as i32) as u32;

    let code2_ref = code2.unwrap_or(code);
    let code2_q_ref = code2_q.or(code_q);

    for (i, &p_off) in pos.iter().enumerate() {
        let p = coff + p_off;
        let mut j = p.floor() as i32;
        let k = ((p - j as f64) * SDR_N_CODES as f64) as usize;
        if j < 0 {
            j += n_samp as i32;
        } else if j >= n_samp as i32 {
            j -= n_samp as i32;
        }
        js[i] = j as usize;
        slice_off[i] = k * n_samp;
    }

    let buff_n = buff.data.len();
    let mut c0 = 0usize;
    while c0 < n_samp {
        let len = MIX_CORR_CHUNK.min(n_samp - c0);
        let ix2 = (ix + c0) % buff_n;
        let p = p0.wrapping_add(sp.wrapping_mul(c0 as u32));
        if ix2 + len <= buff_n {
            mix_carr_p(&buff.data, ix2, len, p, sp, true, &mut iq[..len]);
        } else {
            let m = buff_n - ix2;
            mix_carr_p(&buff.data, ix2, m, p, sp, true, &mut iq[..m]);
            mix_carr_p(
                &buff.data,
                0,
                len - m,
                p.wrapping_add(sp.wrapping_mul(m as u32)),
                sp,
                true,
                &mut iq[m..len],
            );
        }

        for i in 0..n {
            let j = js[i];
            let off = slice_off[i];
            let a1 = (c0 + len).min(j);
            let b0 = c0.max(j);
            if a1 > c0 {
                let s_idx = off + n_samp - j + c0;
                let cnt = a1 - c0;
                if let Some(cq) = code_q {
                    dot_iq_code2_acc(
                        &iq[..cnt],
                        &code[s_idx..s_idx + cnt],
                        &cq[s_idx..s_idx + cnt],
                        cnt,
                        &mut s1_i[i],
                        &mut s1_q[i],
                        &mut q1_i[i],
                        &mut q1_q[i],
                    );
                } else {
                    dot_iq_code_acc(
                        &iq[..cnt],
                        &code[s_idx..s_idx + cnt],
                        cnt,
                        &mut s1_i[i],
                        &mut s1_q[i],
                    );
                }
            }
            if b0 < c0 + len {
                let iq_off = b0 - c0;
                let s_idx = off + b0 - j;
                let cnt = c0 + len - b0;
                if let Some(cq2) = code2_q_ref {
                    dot_iq_code2_acc(
                        &iq[iq_off..iq_off + cnt],
                        &code2_ref[s_idx..s_idx + cnt],
                        &cq2[s_idx..s_idx + cnt],
                        cnt,
                        &mut s2_i[i],
                        &mut s2_q[i],
                        &mut q2_i[i],
                        &mut q2_q[i],
                    );
                } else {
                    dot_iq_code_acc(
                        &iq[iq_off..iq_off + cnt],
                        &code2_ref[s_idx..s_idx + cnt],
                        cnt,
                        &mut s2_i[i],
                        &mut s2_q[i],
                    );
                }
            }
        }
        c0 += len;
    }

    if code_q.is_some() {
        for i in 0..n {
            corr1[i][0] = (s1_i[i] + q1_q[i]) as f32 * cscale;
            corr1[i][1] = (s1_q[i] - q1_i[i]) as f32 * cscale;
            corr2[i][0] = (s2_i[i] + q2_q[i]) as f32 * cscale;
            corr2[i][1] = (s2_q[i] - q2_i[i]) as f32 * cscale;
        }
    } else {
        for i in 0..n {
            corr1[i][0] = s1_i[i] as f32 * cscale;
            corr1[i][1] = s1_q[i] as f32 * cscale;
            corr2[i][0] = s2_i[i] as f32 * cscale;
            corr2[i][1] = s2_q[i] as f32 * cscale;
        }
    }

    let mut dot_epl = 0.0_f32;
    for i in 0..n.min(3) {
        dot_epl += corr1[i][0] * corr2[i][0] + corr1[i][1] * corr2[i][1];
    }
    let sign = if pol != 0 {
        if pol > 0 { 1.0_f32 } else { -1.0_f32 }
    } else if dot_epl < 0.0_f32 {
        -1.0_f32
    } else {
        1.0_f32
    };

    let n_f = n_samp as f32;
    for i in 0..n {
        corr[i][0] = (corr1[i][0] + sign * corr2[i][0]) / n_f;
        corr[i][1] = (corr1[i][1] + sign * corr2[i][1]) / n_f;
    }
    c_split[0] = corr1[0];
    c_split[1] = corr2[0];
}

/// Standard multi-tap correlator matching `sdr_corr_std` (Regime B).
#[allow(clippy::too_many_arguments)]
pub fn sdr_corr_std(
    buff: &SdrBuff,
    ix: usize,
    n_samp: usize,
    fs: f64,
    fc: f64,
    phi: f64,
    code: &[i8],
    _code_sum: &[i32],
    code_q: Option<&[i8]>,
    _code_sum_q: Option<&[i32]>,
    scale: i32,
    coff: f64,
    pos: &[f64],
    pol: i32,
    corr: &mut [SdrCpx],
    c_split: &mut [SdrCpx; 2],
) {
    sdr_corr_std2(
        buff, ix, n_samp, fs, fc, phi, code, code_q, None, None, scale, coff, pos, pol, corr,
        c_split,
    );
}

// ---- Self-contained mixed-radix Stockham autosort f32 complex FFT -----------

/// Precomputed mixed-radix complex FFT plan (no external dependencies).
#[derive(Clone, Debug)]
pub struct FftPlan {
    n: usize,
    factors: Vec<usize>,
    tw_fwd: Vec<SdrCpx>,
    tw_bwd: Vec<SdrCpx>,
}

impl FftPlan {
    /// Factors `n` preferring radices `8, 5, 4, 3, 2` (exact for `8000 = 8*8*5*5*5`).
    pub fn new(n: usize) -> Self {
        assert!(n >= 1, "FFT size must be >= 1");
        let mut factors = Vec::new();
        let mut rem = n;
        for &p in &[8usize, 5, 4, 3, 2] {
            while rem.is_multiple_of(p) {
                factors.push(p);
                rem /= p;
            }
        }
        let mut d = 7usize;
        while d * d <= rem {
            while rem.is_multiple_of(d) {
                factors.push(d);
                rem /= d;
            }
            d += 2;
        }
        if rem > 1 {
            factors.push(rem);
        }

        let mut tw_fwd = Vec::with_capacity(n);
        let mut tw_bwd = Vec::with_capacity(n);
        let n_f = n as f64;
        for k in 0..n {
            let ang = -2.0 * PI * k as f64 / n_f;
            let c = ang.cos() as f32;
            let s = ang.sin() as f32;
            tw_fwd.push([c, s]);
            tw_bwd.push([c, -s]);
        }

        Self {
            n,
            factors,
            tw_fwd,
            tw_bwd,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.n
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Executes an out-of-place complex DFT using caller-supplied scratch buffer (`len >= n`).
    pub fn execute(
        &self,
        input: &[SdrCpx],
        dir: i32,
        scratch: &mut [SdrCpx],
        output: &mut [SdrCpx],
    ) {
        let n = self.n;
        debug_assert!(input.len() >= n && scratch.len() >= n && output.len() >= n);
        if n == 1 {
            output[0] = input[0];
            return;
        }
        let tw = if dir == SDR_FFT_FORWARD {
            &self.tw_fwd
        } else {
            &self.tw_bwd
        };
        let sign = if dir == SDR_FFT_FORWARD {
            -1.0_f32
        } else {
            1.0_f32
        };

        let num_stages = self.factors.len();
        // Ensure final stage always lands directly in `output`.
        let mut write_to_output = num_stages % 2 == 1;
        let mut src_is_input = true;
        let mut mh = 1usize;

        for &r in &self.factors {
            let ns = n / (r * mh);
            if src_is_input {
                let dst = if write_to_output {
                    &mut output[..n]
                } else {
                    &mut scratch[..n]
                };
                stage_dispatch(&input[..n], dst, r, ns, mh, tw, sign);
                src_is_input = false;
            } else if write_to_output {
                stage_dispatch(&scratch[..n], &mut output[..n], r, ns, mh, tw, sign);
            } else {
                stage_dispatch(&output[..n], &mut scratch[..n], r, ns, mh, tw, sign);
            }
            mh *= r;
            write_to_output = !write_to_output;
        }
    }
}

#[inline]
fn cmul(a: SdrCpx, b: SdrCpx) -> SdrCpx {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

fn stage_dispatch(
    src: &[SdrCpx],
    dst: &mut [SdrCpx],
    r: usize,
    ns: usize,
    mh: usize,
    tw: &[SdrCpx],
    sign: f32,
) {
    match r {
        2 => stage_r2(src, dst, ns, mh, tw),
        4 => stage_r4(src, dst, ns, mh, tw, sign),
        5 => stage_r5(src, dst, ns, mh, tw, sign),
        8 => stage_r8(src, dst, ns, mh, tw, sign),
        3 => stage_r3(src, dst, ns, mh, tw, sign),
        _ => stage_generic(src, dst, r, ns, mh, tw),
    }
}

fn stage_r2(src: &[SdrCpx], dst: &mut [SdrCpx], ns: usize, mh: usize, tw: &[SdrCpx]) {
    let s1 = ns * mh;
    for j in 0..ns {
        let base_in = j * mh;
        let base_out = j * 2 * mh;
        for t in 0..mh {
            let a = src[base_in + t];
            let b = if t == 0 {
                src[base_in + s1 + t]
            } else {
                cmul(src[base_in + s1 + t], tw[t * ns])
            };
            dst[base_out + t] = [a[0] + b[0], a[1] + b[1]];
            dst[base_out + mh + t] = [a[0] - b[0], a[1] - b[1]];
        }
    }
}

fn stage_r3(src: &[SdrCpx], dst: &mut [SdrCpx], ns: usize, mh: usize, tw: &[SdrCpx], sign: f32) {
    const TAUR: f32 = -0.5;
    let taui = sign * (3.0_f64.sqrt() as f32 * 0.5);
    let stride = ns * mh;
    for j in 0..ns {
        let bi = j * mh;
        let bo = j * 3 * mh;
        for t in 0..mh {
            let x0 = src[bi + t];
            let (x1, x2) = if t == 0 {
                (src[bi + stride], src[bi + 2 * stride])
            } else {
                let w1 = tw[t * ns];
                let w2 = tw[2 * t * ns];
                (
                    cmul(src[bi + stride + t], w1),
                    cmul(src[bi + 2 * stride + t], w2),
                )
            };
            let t1r = x1[0] + x2[0];
            let t1i = x1[1] + x2[1];
            let t2r = x0[0] + TAUR * t1r;
            let t2i = x0[1] + TAUR * t1i;
            let t3r = taui * (x1[0] - x2[0]);
            let t3i = taui * (x1[1] - x2[1]);
            dst[bo + t] = [x0[0] + t1r, x0[1] + t1i];
            dst[bo + mh + t] = [t2r - t3i, t2i + t3r];
            dst[bo + 2 * mh + t] = [t2r + t3i, t2i - t3r];
        }
    }
}

fn stage_r4(src: &[SdrCpx], dst: &mut [SdrCpx], ns: usize, mh: usize, tw: &[SdrCpx], sign: f32) {
    let stride = ns * mh;
    for j in 0..ns {
        let bi = j * mh;
        let bo = j * 4 * mh;
        for t in 0..mh {
            let x0 = src[bi + t];
            let (x1, x2, x3) = if t == 0 {
                (src[bi + stride], src[bi + 2 * stride], src[bi + 3 * stride])
            } else {
                let k = t * ns;
                (
                    cmul(src[bi + stride + t], tw[k]),
                    cmul(src[bi + 2 * stride + t], tw[2 * k]),
                    cmul(src[bi + 3 * stride + t], tw[3 * k]),
                )
            };
            let a0 = [x0[0] + x2[0], x0[1] + x2[1]];
            let a1 = [x0[0] - x2[0], x0[1] - x2[1]];
            let b0 = [x1[0] + x3[0], x1[1] + x3[1]];
            let b1 = [x1[0] - x3[0], x1[1] - x3[1]];
            // ±j * b1 = (-sign * b1.im, sign * b1.re)
            let jr = -sign * b1[1];
            let ji = sign * b1[0];
            dst[bo + t] = [a0[0] + b0[0], a0[1] + b0[1]];
            dst[bo + mh + t] = [a1[0] + jr, a1[1] + ji];
            dst[bo + 2 * mh + t] = [a0[0] - b0[0], a0[1] - b0[1]];
            dst[bo + 3 * mh + t] = [a1[0] - jr, a1[1] - ji];
        }
    }
}

fn stage_r5(src: &[SdrCpx], dst: &mut [SdrCpx], ns: usize, mh: usize, tw: &[SdrCpx], sign: f32) {
    #[cfg(feature = "rattle")]
    {
        if crate::rattle_bridge::try_fft_stage_r5(
            src.as_flattened(),
            dst.as_flattened_mut(),
            ns,
            mh,
            tw.as_flattened(),
            sign,
        ) {
            return;
        }
    }
    // cos(2pi/5), sin(2pi/5), cos(4pi/5), sin(4pi/5)
    let tr11 = (2.0 * PI / 5.0).cos() as f32;
    let ti11 = sign * (2.0 * PI / 5.0).sin() as f32;
    let tr12 = (4.0 * PI / 5.0).cos() as f32;
    let ti12 = sign * (4.0 * PI / 5.0).sin() as f32;
    let stride = ns * mh;

    for j in 0..ns {
        let bi = j * mh;
        let bo = j * 5 * mh;
        {
            let x0 = src[bi];
            let x1 = src[bi + stride];
            let x2 = src[bi + 2 * stride];
            let x3 = src[bi + 3 * stride];
            let x4 = src[bi + 4 * stride];
            let s1r = x1[0] + x4[0];
            let s1i = x1[1] + x4[1];
            let d1r = x1[0] - x4[0];
            let d1i = x1[1] - x4[1];
            let s2r = x2[0] + x3[0];
            let s2i = x2[1] + x3[1];
            let d2r = x2[0] - x3[0];
            let d2i = x2[1] - x3[1];
            let c1r = x0[0] + tr11 * s1r + tr12 * s2r;
            let c1i = x0[1] + tr11 * s1i + tr12 * s2i;
            let c2r = x0[0] + tr12 * s1r + tr11 * s2r;
            let c2i = x0[1] + tr12 * s1i + tr11 * s2i;
            let e1r = ti11 * d1r + ti12 * d2r;
            let e1i = ti11 * d1i + ti12 * d2i;
            let e2r = ti12 * d1r - ti11 * d2r;
            let e2i = ti12 * d1i - ti11 * d2i;
            dst[bo] = [x0[0] + s1r + s2r, x0[1] + s1i + s2i];
            dst[bo + mh] = [c1r - e1i, c1i + e1r];
            dst[bo + 2 * mh] = [c2r - e2i, c2i + e2r];
            dst[bo + 3 * mh] = [c2r + e2i, c2i - e2r];
            dst[bo + 4 * mh] = [c1r + e1i, c1i - e1r];
        }
        for t in 1..mh {
            let x0 = src[bi + t];
            let k = t * ns;
            let x1 = cmul(src[bi + stride + t], tw[k]);
            let x2 = cmul(src[bi + 2 * stride + t], tw[2 * k]);
            let x3 = cmul(src[bi + 3 * stride + t], tw[3 * k]);
            let x4 = cmul(src[bi + 4 * stride + t], tw[4 * k]);
            let s1r = x1[0] + x4[0];
            let s1i = x1[1] + x4[1];
            let d1r = x1[0] - x4[0];
            let d1i = x1[1] - x4[1];
            let s2r = x2[0] + x3[0];
            let s2i = x2[1] + x3[1];
            let d2r = x2[0] - x3[0];
            let d2i = x2[1] - x3[1];

            let c1r = x0[0] + tr11 * s1r + tr12 * s2r;
            let c1i = x0[1] + tr11 * s1i + tr12 * s2i;
            let c2r = x0[0] + tr12 * s1r + tr11 * s2r;
            let c2i = x0[1] + tr12 * s1i + tr11 * s2i;
            let e1r = ti11 * d1r + ti12 * d2r;
            let e1i = ti11 * d1i + ti12 * d2i;
            let e2r = ti12 * d1r - ti11 * d2r;
            let e2i = ti12 * d1i - ti11 * d2i;

            dst[bo + t] = [x0[0] + s1r + s2r, x0[1] + s1i + s2i];
            dst[bo + mh + t] = [c1r - e1i, c1i + e1r];
            dst[bo + 2 * mh + t] = [c2r - e2i, c2i + e2r];
            dst[bo + 3 * mh + t] = [c2r + e2i, c2i - e2r];
            dst[bo + 4 * mh + t] = [c1r + e1i, c1i - e1r];
        }
    }
}

fn stage_r8(src: &[SdrCpx], dst: &mut [SdrCpx], ns: usize, mh: usize, tw: &[SdrCpx], sign: f32) {
    #[cfg(feature = "rattle")]
    {
        if crate::rattle_bridge::try_fft_stage_r8(
            src.as_flattened(),
            dst.as_flattened_mut(),
            ns,
            mh,
            tw.as_flattened(),
            sign,
        ) {
            return;
        }
    }
    let s1 = 0.7071067811865476_f32;
    let stride = ns * mh;

    for j in 0..ns {
        let bi = j * mh;
        let bo = j * 8 * mh;
        for t in 0..mh {
            let x0 = src[bi + t];
            let (x1, x2, x3, x4, x5, x6, x7) = if t == 0 {
                (
                    src[bi + stride],
                    src[bi + 2 * stride],
                    src[bi + 3 * stride],
                    src[bi + 4 * stride],
                    src[bi + 5 * stride],
                    src[bi + 6 * stride],
                    src[bi + 7 * stride],
                )
            } else {
                let k = t * ns;
                (
                    cmul(src[bi + stride + t], tw[k]),
                    cmul(src[bi + 2 * stride + t], tw[2 * k]),
                    cmul(src[bi + 3 * stride + t], tw[3 * k]),
                    cmul(src[bi + 4 * stride + t], tw[4 * k]),
                    cmul(src[bi + 5 * stride + t], tw[5 * k]),
                    cmul(src[bi + 6 * stride + t], tw[6 * k]),
                    cmul(src[bi + 7 * stride + t], tw[7 * k]),
                )
            };

            // Even 4-point DFT: (x0, x2, x4, x6)
            let a0 = [x0[0] + x4[0], x0[1] + x4[1]];
            let a1 = [x0[0] - x4[0], x0[1] - x4[1]];
            let a2 = [x2[0] + x6[0], x2[1] + x6[1]];
            let a3 = [x2[0] - x6[0], x2[1] - x6[1]];
            let e0 = [a0[0] + a2[0], a0[1] + a2[1]];
            let e2 = [a0[0] - a2[0], a0[1] - a2[1]];
            let e1 = [a1[0] - sign * a3[1], a1[1] + sign * a3[0]];
            let e3 = [a1[0] + sign * a3[1], a1[1] - sign * a3[0]];

            // Odd 4-point DFT: (x1, x3, x5, x7)
            let b0 = [x1[0] + x5[0], x1[1] + x5[1]];
            let b1 = [x1[0] - x5[0], x1[1] - x5[1]];
            let b2 = [x3[0] + x7[0], x3[1] + x7[1]];
            let b3 = [x3[0] - x7[0], x3[1] - x7[1]];
            let o0 = [b0[0] + b2[0], b0[1] + b2[1]];
            let o2 = [b0[0] - b2[0], b0[1] - b2[1]];
            let o1 = [b1[0] - sign * b3[1], b1[1] + sign * b3[0]];
            let o3 = [b1[0] + sign * b3[1], b1[1] - sign * b3[0]];

            // Twiddle odd outputs by W_8^p = exp(sign * j * 2pi * p / 8)
            let t0 = o0;
            let t1 = [s1 * (o1[0] - sign * o1[1]), s1 * (o1[1] + sign * o1[0])];
            let t2 = [-sign * o2[1], sign * o2[0]];
            let t3 = [-s1 * (o3[0] + sign * o3[1]), s1 * (sign * o3[0] - o3[1])];

            dst[bo + t] = [e0[0] + t0[0], e0[1] + t0[1]];
            dst[bo + mh + t] = [e1[0] + t1[0], e1[1] + t1[1]];
            dst[bo + 2 * mh + t] = [e2[0] + t2[0], e2[1] + t2[1]];
            dst[bo + 3 * mh + t] = [e3[0] + t3[0], e3[1] + t3[1]];
            dst[bo + 4 * mh + t] = [e0[0] - t0[0], e0[1] - t0[1]];
            dst[bo + 5 * mh + t] = [e1[0] - t1[0], e1[1] - t1[1]];
            dst[bo + 6 * mh + t] = [e2[0] - t2[0], e2[1] - t2[1]];
            dst[bo + 7 * mh + t] = [e3[0] - t3[0], e3[1] - t3[1]];
        }
    }
}

fn stage_generic(
    src: &[SdrCpx],
    dst: &mut [SdrCpx],
    r: usize,
    ns: usize,
    mh: usize,
    tw: &[SdrCpx],
) {
    let n = r * ns * mh;
    let stride = ns * mh;
    let step_r = n / r;
    let mut tmp = vec![[0.0_f32; 2]; r];
    for j in 0..ns {
        let bi = j * mh;
        let bo = j * r * mh;
        for t in 0..mh {
            for (q, slot) in tmp.iter_mut().enumerate() {
                let x = src[bi + q * stride + t];
                *slot = if t == 0 || q == 0 {
                    x
                } else {
                    cmul(x, tw[(q * t * ns) % n])
                };
            }
            for p in 0..r {
                let mut re = tmp[0][0];
                let mut im = tmp[0][1];
                for (q, &xq) in tmp.iter().enumerate().skip(1) {
                    let w = tw[(p * q * step_r) % n];
                    re += xq[0] * w[0] - xq[1] * w[1];
                    im += xq[0] * w[1] + xq[1] * w[0];
                }
                dst[bo + p * mh + t] = [re, im];
            }
        }
    }
}

fn cached_fft_plan(n: usize) -> FftPlan {
    static CACHE: OnceLock<Mutex<HashMap<usize, FftPlan>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    let mut map = cache.lock().expect("FFT plan cache poisoned");
    map.entry(n).or_insert_with(|| FftPlan::new(n)).clone()
}

/// Complex FFT/IFFT matching `sdr_cpx_fft` (unnormalized forward/backward).
pub fn sdr_cpx_fft(input: &[SdrCpx], n: usize, dir: i32, output: &mut [SdrCpx]) -> bool {
    if (dir != SDR_FFT_FORWARD && dir != SDR_FFT_BACKWARD) || n == 0 {
        return false;
    }
    let plan = cached_fft_plan(n);
    let mut scratch = vec![[0.0_f32; 2]; n];
    plan.execute(input, dir, &mut scratch, output);
    true
}

/// Generates resampled, zero-padded, conjugated code DFT (`sdr_gen_code_fft`, Regime B).
#[allow(clippy::too_many_arguments)]
pub fn sdr_gen_code_fft(
    code_i: &[i8],
    code_q: Option<&[i8]>,
    len_code: usize,
    t: f64,
    coff: f64,
    fs: f64,
    n: usize,
    nz: usize,
    code_fft: &mut [SdrCpx],
) {
    let n_tot = n + nz;
    let dx = len_code as f64 / t / fs;
    let mut code_res = vec![[0.0_f32; 2]; n_tot];
    let len_i = len_code as i32;
    for (i, slot) in code_res.iter_mut().enumerate().take(n) {
        let j = (((coff * fs + i as f64) * dx) as i32 % len_i) as usize;
        slot[0] = code_i[j] as f32;
        slot[1] = code_q.map_or(0.0_f32, |q| q[j] as f32);
    }
    sdr_cpx_fft(&code_res, n_tot, SDR_FFT_FORWARD, &mut code_fft[..n_tot]);
    for slot in &mut code_fft[..n_tot] {
        slot[1] = -slot[1];
    }
}

/// Scratch workspace for allocation-free repeated `sdr_corr_fft` / `sdr_search_code` calls.
pub struct CorrFftWorkspace {
    pub plan: FftPlan,
    pub c_a: Vec<SdrCpx>,
    pub c_b: Vec<SdrCpx>,
    pub scratch: Vec<SdrCpx>,
    pub x_spec: Vec<SdrCpx>,
}

impl CorrFftWorkspace {
    pub fn new(n: usize) -> Self {
        Self {
            plan: FftPlan::new(n),
            c_a: vec![[0.0_f32; 2]; n],
            c_b: vec![[0.0_f32; 2]; n],
            scratch: vec![[0.0_f32; 2]; n],
            x_spec: vec![[0.0_f32; 2]; n],
        }
    }
}

/// Allocation-free FFT correlator using preallocated `CorrFftWorkspace`.
#[allow(clippy::too_many_arguments)]
pub fn sdr_corr_fft_with_ws(
    buff: &SdrBuff,
    ix: usize,
    n: usize,
    fs: f64,
    fc: f64,
    phi: f64,
    code_fft: &[SdrCpx],
    corr: &mut [SdrCpx],
    ws: &mut CorrFftWorkspace,
) {
    let step = fc / fs;
    if ix + n <= buff.data.len() {
        mix_carr_f32(buff, ix, n, phi, step, &mut ws.c_a[..n]);
    } else {
        let m = buff.data.len() - ix;
        mix_carr_f32(buff, ix, m, phi, step, &mut ws.c_a[..m]);
        mix_carr_f32(
            buff,
            0,
            n - m,
            phi + step * m as f64,
            step,
            &mut ws.c_a[m..n],
        );
    }
    ws.plan.execute(
        &ws.c_a[..n],
        SDR_FFT_FORWARD,
        &mut ws.scratch[..n],
        &mut ws.c_b[..n],
    );
    let scale = 1.0_f32 / n as f32 / n as f32;
    sdr_cpx_mul(&ws.c_b[..n], &code_fft[..n], n, scale, &mut ws.c_a[..n]);
    ws.plan.execute(
        &ws.c_a[..n],
        SDR_FFT_BACKWARD,
        &mut ws.scratch[..n],
        &mut corr[..n],
    );
}

/// FFT correlator matching `sdr_corr_fft` (Regime B).
#[allow(clippy::too_many_arguments)]
pub fn sdr_corr_fft(
    buff: &SdrBuff,
    ix: usize,
    n: usize,
    fs: f64,
    fc: f64,
    phi: f64,
    code_fft: &[SdrCpx],
    corr: &mut [SdrCpx],
) {
    let mut ws = CorrFftWorkspace::new(n);
    sdr_corr_fft_with_ws(buff, ix, n, fs, fc, phi, code_fft, corr, &mut ws);
}

/// Shared-DFT parallel code search matching `sdr_search_code_dft(..., D=1, ...)` using `ws`.
#[allow(clippy::too_many_arguments)]
pub fn sdr_search_code_with_ws(
    code_fft: &[SdrCpx],
    buff: &SdrBuff,
    ix: usize,
    n: usize,
    fs: f64,
    fi: f64,
    fds: &[f32],
    p_out: &mut [f32],
    ws: &mut CorrFftWorkspace,
    iq_tmp: &mut [SdrCpx16],
    k_bins: &mut Vec<usize>,
) {
    let len_fds = fds.len();
    k_bins.clear();
    let mut can_share = true;
    for &fd in fds {
        let s = (fd as f64 - fds[0] as f64) * n as f64 / fs;
        let sr = (s + 0.5).floor();
        if (s - sr).abs() > 1e-3 {
            can_share = false;
            break;
        }
        let m = n as i32;
        k_bins.push(((sr as i32 % m + m) % m) as usize);
    }

    if can_share {
        sdr_mix_carr(buff, ix, n, fs, fi + fds[0] as f64, 0.0, &mut iq_tmp[..n]);
        cvt_cpx16(&iq_tmp[..n], &mut ws.c_a[..n]);
        ws.plan.execute(
            &ws.c_a[..n],
            SDR_FFT_FORWARD,
            &mut ws.scratch[..n],
            &mut ws.x_spec[..n],
        );
        let scale = 1.0_f32 / n as f32 / n as f32;
        for (i, &ki) in k_bins.iter().enumerate().take(len_fds) {
            sdr_cpx_mul(
                &ws.x_spec[ki..n],
                &code_fft[..n - ki],
                n - ki,
                scale,
                &mut ws.c_a[..n - ki],
            );
            sdr_cpx_mul(
                &ws.x_spec[..ki],
                &code_fft[n - ki..n],
                ki,
                scale,
                &mut ws.c_a[n - ki..n],
            );
            ws.plan.execute(
                &ws.c_a[..n],
                SDR_FFT_BACKWARD,
                &mut ws.scratch[..n],
                &mut ws.c_b[..n],
            );
            let row = &mut p_out[i * n..(i + 1) * n];
            for (dst, &c) in row.iter_mut().zip(ws.c_b[..n].iter()) {
                *dst += c[0] * c[0] + c[1] * c[1];
            }
        }
        return;
    }

    let mut corr = vec![[0.0_f32; 2]; n];
    for (i, &fd) in fds.iter().enumerate() {
        sdr_corr_fft_with_ws(
            buff,
            ix,
            n,
            fs,
            fi + fd as f64,
            0.0,
            code_fft,
            &mut corr,
            ws,
        );
        let row = &mut p_out[i * n..(i + 1) * n];
        for (dst, &c) in row.iter_mut().zip(corr.iter()) {
            *dst += c[0] * c[0] + c[1] * c[1];
        }
    }
}

/// Parallel code search matching `sdr_search_code` (Regime B).
#[allow(clippy::too_many_arguments)]
pub fn sdr_search_code(
    code_fft: &[SdrCpx],
    _t: f64,
    buff: &SdrBuff,
    ix: usize,
    n: usize,
    fs: f64,
    fi: f64,
    fds: &[f32],
    p_out: &mut [f32],
) {
    let mut ws = CorrFftWorkspace::new(n);
    let mut iq_tmp = vec![SdrCpx16::default(); n];
    let mut k_bins = Vec::with_capacity(fds.len());
    sdr_search_code_with_ws(
        code_fft,
        buff,
        ix,
        n,
        fs,
        fi,
        fds,
        p_out,
        &mut ws,
        &mut iq_tmp,
        &mut k_bins,
    );
}

/// Doppler frequency search bins matching `sdr_dop_bins`.
pub fn sdr_dop_bins(t: f64, dop: f32, max_dop: f32) -> Vec<f32> {
    let step = (DOP_STEP / t) as f32;
    let len_fds = (2.0 * max_dop as f64 / step as f64) as usize + 1;
    let mut fds = Vec::with_capacity(len_fds);
    for i in 0..len_fds {
        fds.push(dop - max_dop + i as f32 * step);
    }
    fds
}

/// Maximum correlation power and C/N0 (dB-Hz) matching `sdr_corr_max`.
pub fn sdr_corr_max(p: &[f32], n: usize, n_max: usize, m: usize, t: f64) -> (f32, [usize; 2]) {
    let mut p_max = 0.0_f64;
    let mut p_ave = 0.0_f64;
    let mut count = 0_i32;
    let mut ix = [0usize; 2];
    for i in 0..m {
        for j in 0..n_max {
            let v = p[i * n + j] as f64;
            count += 1;
            p_ave += (v - p_ave) / count as f64;
            if v > p_max {
                p_max = v;
                ix[0] = i;
                ix[1] = j;
            }
        }
    }
    let cn0 = if p_ave > 0.0 {
        (10.0 * ((p_max - p_ave) / p_ave / t).log10()) as f32
    } else {
        0.0_f32
    };
    (cn0, ix)
}

/// Fine Doppler frequency by 3-point quadratic interpolation matching `sdr_fine_dop`.
pub fn sdr_fine_dop(p: &[f32], n: usize, fds: &[f32], ix: [usize; 2]) -> f64 {
    let len_fds = fds.len();
    if ix[0] == 0 || ix[0] == len_fds - 1 {
        return fds[ix[0]] as f64;
    }
    let x0 = fds[ix[0] - 1] as f64;
    let x1 = fds[ix[0]] as f64;
    let x2 = fds[ix[0] + 1] as f64;
    let y0 = p[(ix[0] - 1) * n + ix[1]] as f64;
    let y1 = p[ix[0] * n + ix[1]] as f64;
    let y2 = p[(ix[0] + 1) * n + ix[1]] as f64;

    // Exact Lagrange quadratic coefficients p(x) = a*x^2 + b*x + c
    let d0 = (x0 - x1) * (x0 - x2);
    let d1 = (x1 - x0) * (x1 - x2);
    let d2 = (x2 - x0) * (x2 - x1);
    if d0 == 0.0 || d1 == 0.0 || d2 == 0.0 {
        return x1;
    }
    let a = y0 / d0 + y1 / d1 + y2 / d2;
    if a == 0.0 {
        return x1;
    }
    let b = -(y0 * (x1 + x2) / d0 + y1 * (x0 + x2) / d1 + y2 * (x0 + x1) / d2);
    -b / (2.0 * a)
}
