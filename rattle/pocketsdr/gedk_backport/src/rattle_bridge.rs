//! C ABI bridge to proved `pocketsdr` Rattle kernels (`libpocketsdr_rattle.so`).

#[cfg(feature = "rattle")]
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RattleMode {
    Rust,
    Base,
    Opt,
    All,
}

#[cfg(feature = "rattle")]
pub fn mode() -> RattleMode {
    static MODE: OnceLock<RattleMode> = OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("POCKETSDR_RATTLE").as_deref() {
        Ok("rust") => RattleMode::Rust,
        Ok("base") => RattleMode::Base,
        Ok("opt") => RattleMode::Opt,
        Ok("all") | Err(_) => RattleMode::All,
        _ => RattleMode::All,
    })
}

#[cfg(not(feature = "rattle"))]
#[inline(always)]
pub fn mode() -> RattleMode {
    RattleMode::Rust
}

#[cfg(feature = "rattle")]
unsafe extern "C" {
    fn pocketsdr_rattle_lpf_9tap_base(
        i_buf_ptr: *const i32,
        i_buf_len: usize,
        q_buf_ptr: *const i32,
        q_buf_len: usize,
        h_ptr: *const i32,
        h_len: usize,
        out_ptr: *mut u8,
        out_len: usize,
        n: usize,
    );
    fn pocketsdr_rattle_dot_iq_code_base(
        iq_ptr: *const u8,
        iq_len: usize,
        code_ptr: *const i8,
        code_len: usize,
        n: usize,
        out_ptr: *mut i32,
        out_len: usize,
    );
    fn pocketsdr_rattle_cpx_mul_scale_base(
        a_ptr: *const f32,
        a_len: usize,
        b_ptr: *const f32,
        b_len: usize,
        n: usize,
        s: f32,
        c_ptr: *mut f32,
        c_len: usize,
    );
    fn pocketsdr_rattle_lpf_9tap_opt(
        i_buf_ptr: *const i32,
        i_buf_len: usize,
        q_buf_ptr: *const i32,
        q_buf_len: usize,
        h_ptr: *const i32,
        h_len: usize,
        out_ptr: *mut u8,
        out_len: usize,
        n: usize,
    );
    fn pocketsdr_rattle_dot_iq_code_opt(
        iq_ptr: *const u8,
        iq_len: usize,
        code_ptr: *const i8,
        code_len: usize,
        n: usize,
        out_ptr: *mut i32,
        out_len: usize,
    );
    fn pocketsdr_rattle_cpx_mul_scale_opt(
        a_ptr: *const f32,
        a_len: usize,
        b_ptr: *const f32,
        b_len: usize,
        n: usize,
        s: f32,
        c_ptr: *mut f32,
        c_len: usize,
    );
    fn pocketsdr_rattle_fft_stage_r8_opt(
        src_ptr: *const f32,
        src_len: usize,
        dst_ptr: *mut f32,
        dst_len: usize,
        ns: usize,
        mh: usize,
        tw_ptr: *const f32,
        tw_len: usize,
        sign: f32,
    );
    fn pocketsdr_rattle_fft_stage_r5_opt(
        src_ptr: *const f32,
        src_len: usize,
        dst_ptr: *mut f32,
        dst_len: usize,
        ns: usize,
        mh: usize,
        tw_ptr: *const f32,
        tw_len: usize,
        sign: f32,
    );
}

#[cfg(feature = "rattle")]
#[inline]
pub fn try_lpf_9tap(i_buf: &[i32], q_buf: &[i32], h: &[i32], out_cpx8: &mut [u8], n: usize) -> bool {
    if i_buf.len() < n + 8 || q_buf.len() < n + 8 || h.len() < 9 || out_cpx8.len() < n {
        return false;
    }
    match mode() {
        RattleMode::Rust => false,
        RattleMode::Base => {
            unsafe {
                pocketsdr_rattle_lpf_9tap_base(
                    i_buf.as_ptr(),
                    i_buf.len(),
                    q_buf.as_ptr(),
                    q_buf.len(),
                    h.as_ptr(),
                    h.len(),
                    out_cpx8.as_mut_ptr(),
                    out_cpx8.len(),
                    n,
                );
            }
            true
        }
        RattleMode::Opt | RattleMode::All => {
            unsafe {
                pocketsdr_rattle_lpf_9tap_opt(
                    i_buf.as_ptr(),
                    i_buf.len(),
                    q_buf.as_ptr(),
                    q_buf.len(),
                    h.as_ptr(),
                    h.len(),
                    out_cpx8.as_mut_ptr(),
                    out_cpx8.len(),
                    n,
                );
            }
            true
        }
    }
}

#[cfg(feature = "rattle")]
#[inline]
pub fn try_dot_iq_code(iq_bytes: &[u8], code: &[i8], n: usize, out_acc: &mut [i32; 2]) -> bool {
    if iq_bytes.len() < 2 * n || code.len() < n {
        return false;
    }
    match mode() {
        RattleMode::Rust => false,
        RattleMode::Base => {
            unsafe {
                pocketsdr_rattle_dot_iq_code_base(
                    iq_bytes.as_ptr(),
                    iq_bytes.len(),
                    code.as_ptr(),
                    code.len(),
                    n,
                    out_acc.as_mut_ptr(),
                    out_acc.len(),
                );
            }
            true
        }
        RattleMode::Opt | RattleMode::All => {
            unsafe {
                pocketsdr_rattle_dot_iq_code_opt(
                    iq_bytes.as_ptr(),
                    iq_bytes.len(),
                    code.as_ptr(),
                    code.len(),
                    n,
                    out_acc.as_mut_ptr(),
                    out_acc.len(),
                );
            }
            true
        }
    }
}

#[cfg(feature = "rattle")]
#[inline]
pub fn try_cpx_mul_scale(a: &[f32], b: &[f32], n: usize, s: f32, c: &mut [f32]) -> bool {
    if a.len() < 2 * n || b.len() < 2 * n || c.len() < 2 * n {
        return false;
    }
    match mode() {
        RattleMode::Rust => false,
        RattleMode::Base => {
            unsafe {
                pocketsdr_rattle_cpx_mul_scale_base(
                    a.as_ptr(),
                    a.len(),
                    b.as_ptr(),
                    b.len(),
                    n,
                    s,
                    c.as_mut_ptr(),
                    c.len(),
                );
            }
            true
        }
        RattleMode::Opt | RattleMode::All => {
            unsafe {
                pocketsdr_rattle_cpx_mul_scale_opt(
                    a.as_ptr(),
                    a.len(),
                    b.as_ptr(),
                    b.len(),
                    n,
                    s,
                    c.as_mut_ptr(),
                    c.len(),
                );
            }
            true
        }
    }
}

#[cfg(feature = "rattle")]
#[inline]
pub fn try_fft_stage_r8(
    src: &[f32],
    dst: &mut [f32],
    ns: usize,
    mh: usize,
    tw: &[f32],
    sign: f32,
) -> bool {
    let n = 8 * ns * mh;
    if ns == 0 || mh == 0 || n > 65536 || src.len() < 2 * n || dst.len() < 2 * n || tw.len() < 2 * n
    {
        return false;
    }
    match mode() {
        RattleMode::Opt | RattleMode::All => {
            unsafe {
                pocketsdr_rattle_fft_stage_r8_opt(
                    src.as_ptr(),
                    src.len(),
                    dst.as_mut_ptr(),
                    dst.len(),
                    ns,
                    mh,
                    tw.as_ptr(),
                    tw.len(),
                    sign,
                );
            }
            true
        }
        RattleMode::Rust | RattleMode::Base => false,
    }
}

#[cfg(feature = "rattle")]
#[inline]
pub fn try_fft_stage_r5(
    src: &[f32],
    dst: &mut [f32],
    ns: usize,
    mh: usize,
    tw: &[f32],
    sign: f32,
) -> bool {
    let n = 5 * ns * mh;
    if ns == 0 || mh == 0 || n > 65536 || src.len() < 2 * n || dst.len() < 2 * n || tw.len() < 2 * n
    {
        return false;
    }
    match mode() {
        RattleMode::Opt | RattleMode::All => {
            unsafe {
                pocketsdr_rattle_fft_stage_r5_opt(
                    src.as_ptr(),
                    src.len(),
                    dst.as_mut_ptr(),
                    dst.len(),
                    ns,
                    mh,
                    tw.as_ptr(),
                    tw.len(),
                    sign,
                );
            }
            true
        }
        RattleMode::Rust | RattleMode::Base => false,
    }
}
