//! Pinned single-core baseline benchmark for `pocketsdr_gedk::dsp`.
//! Run with: `taskset -c 0 cargo run --offline --release --bin bench_pocketsdr`

use pocketsdr_gedk::dsp::{
    CorrFftWorkspace, SdrBuff, SdrCpx16, SdrLpf, build_code_banks, sdr_corr_fft_with_ws,
    sdr_corr_std, sdr_func_init, sdr_gen_code, sdr_gen_code_fft, sdr_lpf_apply, sdr_mix_carr,
    sdr_res_code, sdr_search_code_with_ws,
};
use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;

const ROUNDS: usize = 31;
const WARMUP: usize = 5;

fn oracle_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../oracle")
}

fn read_bytes(rel: &str) -> Vec<u8> {
    fs::read(oracle_dir().join(rel)).expect("failed to read oracle input")
}

fn read_f32(rel: &str) -> Vec<f32> {
    read_bytes(rel)
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

fn read_f64(rel: &str) -> Vec<f64> {
    read_bytes(rel)
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
        .collect()
}

fn stats_us(mut samples_ns: Vec<u128>) -> (f64, f64, f64) {
    samples_ns.sort_unstable();
    let n = samples_ns.len();
    let med = samples_ns[n / 2] as f64 / 1000.0;
    let p99_idx = ((n - 1) * 99) / 100;
    let p99 = samples_ns[p99_idx] as f64 / 1000.0;
    let min = samples_ns[0] as f64 / 1000.0;
    (med, p99, min)
}

fn bench_kernel<F: FnMut()>(name: &str, iters: usize, rounds: usize, mut f: F) -> f64 {
    for _ in 0..WARMUP {
        for _ in 0..iters {
            f();
        }
    }
    let mut times = Vec::with_capacity(rounds);
    for _ in 0..rounds {
        let t0 = Instant::now();
        for _ in 0..iters {
            f();
        }
        times.push(t0.elapsed().as_nanos() / iters as u128);
    }
    let (med, p99, min) = stats_us(times);
    println!(
        "BENCH {name:24} rounds={rounds} iters={iters:4} median={med:9.3} us  p99={p99:9.3} us  min={min:9.3} us"
    );
    med
}

fn main() {
    sdr_func_init();

    const LEN_CODE: usize = 1023;
    const T_CODE: f64 = 0.001;
    const FS: f64 = 4.0e6;
    const FI: f64 = 1.0e6;
    const FD_TRUE: f64 = 1500.0;
    const PHI0: f64 = 0.125;
    const DELAY_SAMP: f64 = 1234.0;
    const N: usize = 4000;
    const N_FFT: usize = 8000;
    const LPF_FC: f64 = 1.0e6;

    let buff_if = SdrBuff::from_bytes(read_bytes("inputs/if_l1ca_prn1_fd1500_c1234_awgn.bin"), 2);
    let fds = read_f32("inputs/dop_bins_l1ca.bin");
    let pos_epln = read_f64("inputs/corr_std_taps_l1ca.bin");
    let code = sdr_gen_code("L1CA", 1).unwrap();
    let (code_bank, code_sum) = build_code_banks(&code, LEN_CODE, T_CODE, FS, N);

    let mut code_fft = vec![[0.0_f32; 2]; N_FFT];
    sdr_gen_code_fft(&code, None, LEN_CODE, T_CODE, 0.0, FS, N, N, &mut code_fft);

    // Preallocated buffers for every kernel (zero hot-path allocations)
    let mut res_out = vec![SdrCpx16::default(); N];
    let mut mix_out = vec![SdrCpx16::default(); N];
    let mut lpf = SdrLpf::new(LPF_FC, FS).unwrap();
    let mut lpf_buf = buff_if.data[..N].to_vec();
    let mut corr_std_out = [[0.0_f32; 2]; 4];
    let mut c_split_out = [[0.0_f32; 2]; 2];
    let mut corr_fft_out = vec![[0.0_f32; 2]; N_FFT];
    let mut p_out = vec![0.0_f32; fds.len() * N_FFT];
    let mut ws = CorrFftWorkspace::new(N_FFT);
    let mut iq_tmp = vec![SdrCpx16::default(); N_FFT];
    let mut k_bins = Vec::with_capacity(fds.len());

    let mut total_med = 0.0_f64;

    total_med += bench_kernel("sdr_res_code_n4000", 500, ROUNDS, || {
        sdr_res_code(&code, None, LEN_CODE, T_CODE, 0.0, FS, N, 0, &mut res_out);
        black_box(&res_out);
    });
    total_med += bench_kernel("sdr_mix_carr_n4000", 500, ROUNDS, || {
        sdr_mix_carr(&buff_if, 0, N, FS, FI + FD_TRUE, PHI0, &mut mix_out);
        black_box(&mix_out);
    });
    total_med += bench_kernel("sdr_lpf_apply_n4000", 200, ROUNDS, || {
        lpf_buf.copy_from_slice(&buff_if.data[..N]);
        lpf.reset();
        sdr_lpf_apply(&mut lpf, &mut lpf_buf);
        black_box(&lpf_buf);
    });
    total_med += bench_kernel("sdr_corr_std_n4000_4tap", 200, ROUNDS, || {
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
            DELAY_SAMP,
            &pos_epln,
            1,
            &mut corr_std_out,
            &mut c_split_out,
        );
        black_box(&corr_std_out);
    });
    total_med += bench_kernel("sdr_corr_fft_n8000", 50, ROUNDS, || {
        sdr_corr_fft_with_ws(
            &buff_if,
            0,
            N_FFT,
            FS,
            FI + FD_TRUE,
            PHI0,
            &code_fft,
            &mut corr_fft_out,
            &mut ws,
        );
        black_box(&corr_fft_out);
    });
    total_med += bench_kernel("sdr_search_code_21x8000", 5, ROUNDS, || {
        p_out.fill(0.0);
        sdr_search_code_with_ws(
            &code_fft,
            &buff_if,
            0,
            N_FFT,
            FS,
            FI,
            &fds,
            &mut p_out,
            &mut ws,
            &mut iq_tmp,
            &mut k_bins,
        );
        black_box(&p_out);
    });

    println!("BENCH sum_of_kernel_medians  {total_med:9.3} us");
}
