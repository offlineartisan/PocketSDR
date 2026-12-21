# Rattle DSP Flow Ledger — `pocketsdr`

- **Upstream:** `tomojitakasu/PocketSDR` (v0.23, commit `b7e40136afa2e19e3237fdb25044794dab6d8284`), BSD-2-Clause
- **Target hardware:** `x86_64-linux`
- **Locked numerical contract:**
  - **Regime A (`0 LSB`)**: `sdr_gen_code` (GPS L1CA PRNs 1, 7, 19, 32), `sdr_res_code`, `sdr_mix_carr`, `sdr_lpf_apply` (9-tap Q13 LPF).
  - **Regime B (`0 ULP` Rattle vs pure-Rust; frozen scalar baseline)**: `sdr_corr_std` (P/E/L/N), `sdr_gen_code_fft`, `sdr_corr_fft`, `sdr_search_code`.

## Stage 1 — Oracle Freeze
- **Status:** `done` (delegated to [stage1-oracle: pocketsdr](t3-thread://v2/1b5c15e2-c8bc-4fd4-a262-ad855a7ed409/thread:delegated-task:command%3Amcp%3A96770c81-b5c7-41b6-8bb0-f05d99b43fa3%3Adelegate-task%3A89d8386a-aabc-497e-95df-e43e60a0a88d))
- **Fixtures:** 5 inputs + 21 goldens, 28/28 SHA-256 verified under `dsp_flow/pocketsdr/oracle/` (`manifest.json`, `sha256sums.txt`), `0` NaN/Inf.
- **Acquisition sanity:** Exact peak bin `1234`, Doppler `1500.0 Hz` (`fine_dop = 1495.47 Hz`), `CN0 = 58.50 dB-Hz`, `SNR = 28.51 dB`; silence all zero.

## Stage 2 — GEDK Pure-Rust Port
- **Status:** `done` (delegated to [stage2-gedk: pocketsdr](t3-thread://v2/1b5c15e2-c8bc-4fd4-a262-ad855a7ed409/thread:delegated-task:command%3Amcp%3A96770c81-b5c7-41b6-8bb0-f05d99b43fa3%3Adelegate-task%3A6ba9df7e-ceda-49d9-bc4a-af836d702603))
- **Parity:** `21/21` golden files verified: **`0 LSB`** on all 11 Regime A files (`sdr_gen_code`, `sdr_res_code`, `sdr_mix_carr`, `sdr_lpf_apply`), **`0 ULP`** on all 5 `corr_std` + silence FFT files, `<= 4.58e-5` on `code_fft`, `<= 6.71e-8` on `corr_fft`, `<= 1.19e-7` on `search_code` (exact peak bin `1234`, Doppler `1500.0 Hz`, `CN0 = 58.50 dB-Hz`, self-contained mixed-radix Stockham FFT).
- **Snapshot:** `gedk_app/orig_snapshot/dsp.rs` (`cmp -s` verified).
- **Pinned baseline (`taskset -c 0`, 31 rounds):** `sdr_res_code = 5.02 us`, `sdr_mix_carr = 2.53 us`, `sdr_lpf_apply = 10.20 us`, `sdr_corr_std = 20.93 us`, `sdr_corr_fft = 156.33 us`, `sdr_search_code = 1633.00 us`.

## Stage 3 — Proved Rattle Baseline
- **Status:** `done`
- **Crates (`prototypes/pocketsdr/`):** `//pocketsdr/base:pocketsdr_base` (`#![total]`, `proved = True`, **0 axioms / 0 postulates / 0 sorry / 0 admit / 0 unproved**), `//pocketsdr:libpocketsdr_rattle.so` (`o3 = True`, `whole_program = True`, `-fuse-ld=bfd`).
- **Kernels & Theorems:** `lpf_9tap_base`, `dot_iq_code_base`, `cpx_mul_scale_base`; mechanized `ℚ` algebraic proofs in `SdrTheorems.antt` (`ring (reify atom)`).
- **Planted-bug check:** 1/1 semantic planted bug in `pocketsdr_base` rejected by `bazel test //pocketsdr/base:pocketsdr_base_test` and restored.

## Stage 4 — Proved Rattle Optimization
- **Status:** `done`
- **Crate (`prototypes/pocketsdr/opt/`):** `//pocketsdr/opt:pocketsdr_opt` (`#![total]`, `proved = True`, **0 axioms**), lane-exact IEEE-754 `f32x8` SIMD specs/proofs (`cmul_scale_f32x8` in `specs/Lib.antt` + `proofs/Lib.antt`), `i32x8` AVX2 `lpf_9tap_opt` & `dot_iq_code_opt`, `f32x8` `cpx_mul_scale_opt`, and proved zero-bounds-check Stockham `fft_stage_r8_opt` / `fft_stage_r5_opt`.
- **Planted-bug check:** 1/1 semantic planted bug (`let diff = p0 + p1;` in `cmul_scale_f32x8`) rejected at proof-check time by `bazel test //pocketsdr/opt:pocketsdr_opt_test` and restored.
- **Disassembly audit (`objdump -d libpocketsdr_rattle.so`):** `422` `ymm` + `1,051` `xmm` SIMD instructions, **`0` `ud2` in hot kernels** (only the 2 runtime `_overflow`/`_panic` stubs).

## Stage 5 — Backport & 3-Way Benchmark
- **Status:** `done`
- **Parity:** `21/21` frozen golden files pass (`0 LSB` on all 11 Regime A files, `0 ULP` on all 5 `corr_std` + silence FFT files, exact acquisition peak bin `1234`, Doppler `1500.0 Hz`, `CN0 = 58.50 dB-Hz`) across all 4 `POCKETSDR_RATTLE` modes (`rust`, `base`, `opt`, `all`).
- **3-way pinned benchmark (`taskset -c 0`, 15 interleaved rounds, `dsp_flow/pocketsdr/bench/{timings.csv,run.json}`):**
  - `sdr_corr_std_n4000_4tap`: `orig = 14.21 us` → `rattle_opt = 8.31 us` (**`1.71×`**) → `backport = 12.22 us` (**`1.16×`**, `33.7%` capture)
  - `sdr_lpf_apply_n4000`: `orig = 10.72 us` → `rattle_opt = 7.96 us` (**`1.35×`**) → `backport = 10.87 us` (`0.99×`)
  - `sdr_corr_fft_n8000`: `orig = 149.82 us` → `rattle_opt = 129.05 us` (**`1.16×`**) → `backport = 147.91 us` (`1.01×`)
  - `sdr_search_code_21x8000`: `orig = 1559.75 us` → `rattle_opt = 1405.38 us` (**`1.11×`**) → `backport = 1472.44 us` (**`1.06×`**, `56.6%` capture)
  - `sdr_res_code_n4000` / `sdr_mix_carr_n4000`: `5.24 → 5.20 → 5.25 us` (`1.01×`) / `2.54 → 2.53 → 2.54 us` (`1.00×`)

## Stage 6 — Final Check
- **Status:** `done`
- **Gate:** `./dsp_flow/pocketsdr/check` exited `0` (zero-axiom check, `bazel test //pocketsdr/... --nocache_test_results`, default zero-Rattle `--offline` tests, Rattle parity across all 4 modes, `orig_snapshot/dsp.rs` intact).
