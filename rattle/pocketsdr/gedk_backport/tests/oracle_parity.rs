//! Oracle parity test suite comparing `pocketsdr_gedk::dsp` against ALL 21 frozen
//! golden files under `dsp_flow/pocketsdr/oracle/golden/`.

use pocketsdr_gedk::dsp::{
    SdrBuff, SdrCpx, SdrCpx16, SdrLpf, build_code_banks, sdr_corr_fft, sdr_corr_max, sdr_corr_std,
    sdr_cpx_abs, sdr_fine_dop, sdr_func_init, sdr_gen_code, sdr_gen_code_fft, sdr_lpf_apply,
    sdr_mix_carr, sdr_res_code, sdr_search_code,
};
use std::fs;
use std::path::PathBuf;

fn oracle_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../oracle")
}

fn read_bytes(rel: &str) -> Vec<u8> {
    let p = oracle_dir().join(rel);
    fs::read(&p).unwrap_or_else(|e| panic!("failed to read {}: {e}", p.display()))
}

fn read_i8(rel: &str) -> Vec<i8> {
    read_bytes(rel).into_iter().map(|b| b as i8).collect()
}

fn read_f32(rel: &str) -> Vec<f32> {
    let raw = read_bytes(rel);
    assert_eq!(raw.len() % 4, 0);
    raw.chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

fn read_f64(rel: &str) -> Vec<f64> {
    let raw = read_bytes(rel);
    assert_eq!(raw.len() % 8, 0);
    raw.chunks_exact(8)
        .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
        .collect()
}

fn read_cpx(rel: &str) -> Vec<SdrCpx> {
    let fs = read_f32(rel);
    assert_eq!(fs.len() % 2, 0);
    fs.chunks_exact(2).map(|c| [c[0], c[1]]).collect()
}

fn read_cpx16(rel: &str) -> Vec<SdrCpx16> {
    let raw = read_bytes(rel);
    assert_eq!(raw.len() % 2, 0);
    raw.chunks_exact(2)
        .map(|c| SdrCpx16 {
            i: c[0] as i8,
            q: c[1] as i8,
        })
        .collect()
}

fn ulp_diff(a: f32, b: f32) -> u32 {
    if a == b {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u32::MAX;
    }
    // Map IEEE-754 sign-magnitude bits to monotonic ordered u32.
    let to_ord = |x: f32| -> u32 {
        let bits = x.to_bits();
        if (bits & 0x8000_0000) != 0 {
            !bits
        } else {
            bits | 0x8000_0000
        }
    };
    to_ord(a).abs_diff(to_ord(b))
}

fn assert_i8_exact(name: &str, got: &[i8], want: &[i8]) {
    assert_eq!(got.len(), want.len(), "{name}: length mismatch");
    let mut max_lsb = 0i32;
    let mut mismatches = 0usize;
    for (g, w) in got.iter().zip(want.iter()) {
        let d = (*g as i32 - *w as i32).abs();
        if d > 0 {
            mismatches += 1;
            max_lsb = max_lsb.max(d);
        }
    }
    println!(
        "PARITY {name:30} regime=A count={:6} mismatches={mismatches} max_lsb={max_lsb}",
        got.len()
    );
    assert_eq!(mismatches, 0, "{name}: max_lsb={max_lsb}");
}

fn assert_u8_exact(name: &str, got: &[u8], want: &[u8]) {
    assert_eq!(got.len(), want.len(), "{name}: length mismatch");
    let mut mismatches = 0usize;
    let mut max_lsb = 0i32;
    for (g, w) in got.iter().zip(want.iter()) {
        if g != w {
            mismatches += 1;
            let di = (pocketsdr_gedk::dsp::sdr_cpx8_i(*g) as i32
                - pocketsdr_gedk::dsp::sdr_cpx8_i(*w) as i32)
                .abs();
            let dq = (pocketsdr_gedk::dsp::sdr_cpx8_q(*g) as i32
                - pocketsdr_gedk::dsp::sdr_cpx8_q(*w) as i32)
                .abs();
            max_lsb = max_lsb.max(di).max(dq);
        }
    }
    println!(
        "PARITY {name:30} regime=A count={:6} mismatches={mismatches} max_lsb={max_lsb}",
        got.len()
    );
    assert_eq!(mismatches, 0, "{name}: max_lsb={max_lsb}");
}

fn assert_cpx16_exact(name: &str, got: &[SdrCpx16], want: &[SdrCpx16]) {
    assert_eq!(got.len(), want.len(), "{name}: length mismatch");
    let mut mismatches = 0usize;
    let mut max_lsb = 0i32;
    for (g, w) in got.iter().zip(want.iter()) {
        let di = (g.i as i32 - w.i as i32).abs();
        let dq = (g.q as i32 - w.q as i32).abs();
        if di > 0 || dq > 0 {
            mismatches += 1;
            max_lsb = max_lsb.max(di).max(dq);
        }
    }
    println!(
        "PARITY {name:30} regime=A count={:6} mismatches={mismatches} max_lsb={max_lsb}",
        got.len()
    );
    assert_eq!(mismatches, 0, "{name}: max_lsb={max_lsb}");
}

fn report_f32_slice(
    name: &str,
    got: &[f32],
    want: &[f32],
    max_abs_tol: f64,
    max_ulp_tol: Option<u32>,
) {
    assert_eq!(got.len(), want.len(), "{name}: length mismatch");
    let mut nonfinite = 0usize;
    let mut max_abs = 0.0_f64;
    let mut max_ulp = 0_u32;
    for (&g, &w) in got.iter().zip(want.iter()) {
        if !g.is_finite() {
            nonfinite += 1;
        }
        let d = (g as f64 - w as f64).abs();
        if d > max_abs {
            max_abs = d;
        }
        let u = ulp_diff(g, w);
        if u > max_ulp {
            max_ulp = u;
        }
    }
    println!(
        "PARITY {name:30} regime=B count={:6} nonfinite={nonfinite} max_abs={max_abs:.6e} max_ulp={max_ulp}",
        got.len()
    );
    assert_eq!(nonfinite, 0, "{name}: non-finite values detected");
    assert!(
        max_abs <= max_abs_tol,
        "{name}: max_abs={max_abs:.6e} > tol={max_abs_tol:.6e}"
    );
    if let Some(ut) = max_ulp_tol {
        assert!(max_ulp <= ut, "{name}: max_ulp={max_ulp} > tol={ut}");
    }
}

fn flatten_cpx(v: &[SdrCpx]) -> Vec<f32> {
    let mut out = Vec::with_capacity(v.len() * 2);
    for c in v {
        out.push(c[0]);
        out.push(c[1]);
    }
    out
}

#[test]
fn oracle_parity_all_21_goldens() {
    sdr_func_init();

    const LEN_CODE: usize = 1023;
    const T_CODE: f64 = 0.001;
    const FS: f64 = 4.0e6;
    const FI: f64 = 1.0e6;
    const FD_TRUE: f64 = 1500.0;
    const PHI0: f64 = 0.125;
    const DELAY_SAMP: usize = 1234;
    const N: usize = 4000;
    const N_FFT: usize = 8000;
    const LPF_FC: f64 = 1.0e6;

    // 1. Regime A: PRN codes 1, 7, 19, 32
    let prns = [1, 7, 19, 32];
    let mut codes = Vec::new();
    for prn in prns {
        let got = sdr_gen_code("L1CA", prn).expect("sdr_gen_code failed");
        let name = format!("code_l1ca_prn{prn:02}");
        let want = read_i8(&format!("golden/{name}.bin"));
        assert_i8_exact(&name, &got, &want);
        codes.push(got);
    }

    // 2. Regime A: sdr_res_code
    let mut res0 = vec![SdrCpx16::default(); N];
    let mut res1000 = vec![SdrCpx16::default(); N];
    sdr_res_code(&codes[0], None, LEN_CODE, T_CODE, 0.0, FS, N, 0, &mut res0);
    sdr_res_code(
        &codes[0],
        None,
        LEN_CODE,
        T_CODE,
        1000.0 / FS,
        FS,
        N,
        0,
        &mut res1000,
    );
    let res0_i: Vec<i8> = res0.iter().map(|c| c.i).collect();
    let res1000_i: Vec<i8> = res1000.iter().map(|c| c.i).collect();
    assert_i8_exact(
        "res_code_l1ca_prn01_c0",
        &res0_i,
        &read_i8("golden/res_code_l1ca_prn01_c0.bin"),
    );
    assert_i8_exact(
        "res_code_l1ca_prn01_c1000",
        &res1000_i,
        &read_i8("golden/res_code_l1ca_prn01_c1000.bin"),
    );

    // Load frozen inputs
    let buff_if = SdrBuff::from_bytes(read_bytes("inputs/if_l1ca_prn1_fd1500_c1234_awgn.bin"), 2);
    let buff_zero = SdrBuff::from_bytes(read_bytes("inputs/if_silence.bin"), 2);
    let lpf_imp_in = read_bytes("inputs/lpf_impulse.bin");
    let fds = read_f32("inputs/dop_bins_l1ca.bin");
    let pos_epln = read_f64("inputs/corr_std_taps_l1ca.bin");

    // 3. Regime A: sdr_mix_carr
    let mut mix_if = vec![SdrCpx16::default(); N];
    let mut mix_zero = vec![SdrCpx16::default(); N];
    sdr_mix_carr(&buff_if, 0, N, FS, FI + FD_TRUE, PHI0, &mut mix_if);
    sdr_mix_carr(&buff_zero, 0, N, FS, FI + FD_TRUE, PHI0, &mut mix_zero);
    assert_cpx16_exact(
        "mix_carr_prn01_n4000",
        &mix_if,
        &read_cpx16("golden/mix_carr_prn01_n4000.bin"),
    );
    assert_cpx16_exact(
        "mix_carr_silence_n4000",
        &mix_zero,
        &read_cpx16("golden/mix_carr_silence_n4000.bin"),
    );

    // 4. Regime B: sdr_corr_std (no FFT -> expect 0 ULP exact)
    let (code_bank, code_sum) = build_code_banks(&codes[0], LEN_CODE, T_CODE, FS, N);
    let mut corr_std = [[0.0_f32; 2]; 4];
    let mut c_std = [[0.0_f32; 2]; 2];
    let mut corr_std_frac = [[0.0_f32; 2]; 4];
    let mut c_std_frac = [[0.0_f32; 2]; 2];
    let mut corr_std_zero = [[0.0_f32; 2]; 4];
    let mut c_std_zero = [[0.0_f32; 2]; 2];

    sdr_corr_std(
        &buff_if,
        0,
        N,
        FS,
        FI + FD_TRUE,
        PHI0,
        &code_bank,
        &code_sum,
        None,
        None,
        1,
        DELAY_SAMP as f64,
        &pos_epln,
        1,
        &mut corr_std,
        &mut c_std,
    );
    sdr_corr_std(
        &buff_if,
        0,
        N,
        FS,
        FI + FD_TRUE,
        PHI0,
        &code_bank,
        &code_sum,
        None,
        None,
        1,
        DELAY_SAMP as f64 + 0.5,
        &pos_epln,
        1,
        &mut corr_std_frac,
        &mut c_std_frac,
    );
    sdr_corr_std(
        &buff_zero,
        0,
        N,
        FS,
        FI + FD_TRUE,
        PHI0,
        &code_bank,
        &code_sum,
        None,
        None,
        1,
        DELAY_SAMP as f64,
        &pos_epln,
        1,
        &mut corr_std_zero,
        &mut c_std_zero,
    );

    report_f32_slice(
        "corr_std_prn01_epln",
        &flatten_cpx(&corr_std),
        &flatten_cpx(&read_cpx("golden/corr_std_prn01_epln.bin")),
        0.0,
        Some(0),
    );
    report_f32_slice(
        "corr_std_prn01_epln_C",
        &flatten_cpx(&c_std),
        &flatten_cpx(&read_cpx("golden/corr_std_prn01_epln_C.bin")),
        0.0,
        Some(0),
    );
    report_f32_slice(
        "corr_std_prn01_frac_epln",
        &flatten_cpx(&corr_std_frac),
        &flatten_cpx(&read_cpx("golden/corr_std_prn01_frac_epln.bin")),
        0.0,
        Some(0),
    );
    report_f32_slice(
        "corr_std_prn01_frac_epln_C",
        &flatten_cpx(&c_std_frac),
        &flatten_cpx(&read_cpx("golden/corr_std_prn01_frac_epln_C.bin")),
        0.0,
        Some(0),
    );
    report_f32_slice(
        "corr_std_silence_epln",
        &flatten_cpx(&corr_std_zero),
        &flatten_cpx(&read_cpx("golden/corr_std_silence_epln.bin")),
        0.0,
        Some(0),
    );

    // 5. Regime B: sdr_gen_code_fft & sdr_corr_fft
    let mut code_fft = vec![[0.0_f32; 2]; N_FFT];
    sdr_gen_code_fft(
        &codes[0],
        None,
        LEN_CODE,
        T_CODE,
        0.0,
        FS,
        N,
        N,
        &mut code_fft,
    );
    // Note: DFT outputs of size 8000 can reach ~200 in magnitude, so 1e-5 relative corresponds to ~1e-3 abs or ~1e-4 abs.
    // Check both absolute tolerance (tight) and print exact max_abs / max_ulp.
    let want_code_fft = read_cpx("golden/code_fft_l1ca_prn01.bin");
    report_f32_slice(
        "code_fft_l1ca_prn01",
        &flatten_cpx(&code_fft),
        &flatten_cpx(&want_code_fft),
        1e-3,
        None,
    );

    let mut corr_fft_if = vec![[0.0_f32; 2]; N_FFT];
    let mut corr_fft_zero = vec![[0.0_f32; 2]; N_FFT];
    sdr_corr_fft(
        &buff_if,
        0,
        N_FFT,
        FS,
        FI + FD_TRUE,
        PHI0,
        &code_fft,
        &mut corr_fft_if,
    );
    sdr_corr_fft(
        &buff_zero,
        0,
        N_FFT,
        FS,
        FI + FD_TRUE,
        PHI0,
        &code_fft,
        &mut corr_fft_zero,
    );
    report_f32_slice(
        "corr_fft_prn01_dop1500",
        &flatten_cpx(&corr_fft_if),
        &flatten_cpx(&read_cpx("golden/corr_fft_prn01_dop1500.bin")),
        1e-5,
        None,
    );
    report_f32_slice(
        "corr_fft_silence",
        &flatten_cpx(&corr_fft_zero),
        &flatten_cpx(&read_cpx("golden/corr_fft_silence.bin")),
        0.0,
        Some(0),
    );

    // 6. Regime B: sdr_search_code
    let p_cnt = fds.len() * N_FFT;
    let mut p_if = vec![0.0_f32; p_cnt];
    let mut p_zero = vec![0.0_f32; p_cnt];
    sdr_search_code(
        &code_fft, T_CODE, &buff_if, 0, N_FFT, FS, FI, &fds, &mut p_if,
    );
    sdr_search_code(
        &code_fft,
        T_CODE,
        &buff_zero,
        0,
        N_FFT,
        FS,
        FI,
        &fds,
        &mut p_zero,
    );
    report_f32_slice(
        "search_code_prn01_P",
        &p_if,
        &read_f32("golden/search_code_prn01_P.bin"),
        1e-5,
        None,
    );
    report_f32_slice(
        "search_code_silence_P",
        &p_zero,
        &read_f32("golden/search_code_silence_P.bin"),
        0.0,
        Some(0),
    );

    // 7. Regime A: 9-tap Q13 LPF
    let mut lpf_if_out = buff_if.data[..N].to_vec();
    let mut lpf_imp_out = lpf_imp_in.clone();
    let mut lpf_zero_out = vec![0_u8; 64];

    let mut lpf = SdrLpf::new(LPF_FC, FS).expect("SdrLpf::new failed");
    sdr_lpf_apply(&mut lpf, &mut lpf_if_out);
    assert_u8_exact(
        "lpf_if_prn01_n4000",
        &lpf_if_out,
        &read_bytes("golden/lpf_if_prn01_n4000.bin"),
    );

    let mut lpf = SdrLpf::new(LPF_FC, FS).expect("SdrLpf::new failed");
    sdr_lpf_apply(&mut lpf, &mut lpf_imp_out);
    assert_u8_exact(
        "lpf_impulse_n64",
        &lpf_imp_out,
        &read_bytes("golden/lpf_impulse_n64.bin"),
    );

    let mut lpf = SdrLpf::new(LPF_FC, FS).expect("SdrLpf::new failed");
    sdr_lpf_apply(&mut lpf, &mut lpf_zero_out);
    assert_u8_exact(
        "lpf_silence_n64",
        &lpf_zero_out,
        &read_bytes("golden/lpf_silence_n64.bin"),
    );

    // 8. Acquisition / tracking sanity checks matching manifest.json
    let (fft_peak_bin, fft_peak_pow) = corr_fft_if[..N]
        .iter()
        .enumerate()
        .map(|(i, c)| (i, c[0] * c[0] + c[1] * c[1]))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
    assert_eq!(fft_peak_bin, DELAY_SAMP);
    assert!((fft_peak_pow as f64 - 7.467558e-1).abs() < 1e-4);

    let (cn0, ix) = sdr_corr_max(&p_if, N_FFT, N, fds.len(), T_CODE);
    let fine_dop = sdr_fine_dop(&p_if, N_FFT, &fds, ix);
    assert_eq!(ix[0], 13);
    assert_eq!(ix[1], DELAY_SAMP);
    assert!((fds[ix[0]] as f64 - FD_TRUE).abs() < 1e-6);
    assert!((fine_dop - 1495.4730).abs() < 1e-2);
    assert!((cn0 as f64 - 58.5044).abs() < 1e-2);

    let (zero_cn0, _) = sdr_corr_max(&p_zero, N_FFT, N, fds.len(), T_CODE);
    assert_eq!(zero_cn0, 0.0);

    println!(
        "SANITY corr_std P={:.6} E={:.6} L={:.6} N={:.6} | corr_fft peak_bin={fft_peak_bin} pow={fft_peak_pow:.6e} | acq dop_idx={} ({:.1} Hz, fine={fine_dop:.4} Hz) bin={} CN0={cn0:.4} dB-Hz",
        sdr_cpx_abs(corr_std[0]),
        sdr_cpx_abs(corr_std[1]),
        sdr_cpx_abs(corr_std[2]),
        sdr_cpx_abs(corr_std[3]),
        ix[0],
        fds[ix[0]],
        ix[1]
    );
}
