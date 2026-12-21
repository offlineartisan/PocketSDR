//! Minimal GEDK status view for the PocketSDR pure-Rust port.

use gedk::prelude::*;

pub struct PocketSdrView {
    pub prn: i32,
    pub dop_hz: f64,
    pub code_bin: usize,
    pub cn0_dbhz: f32,
}

impl Default for PocketSdrView {
    fn default() -> Self {
        Self {
            prn: 1,
            dop_hz: 1500.0,
            code_bin: 1234,
            cn0_dbhz: 58.5,
        }
    }
}

impl Render for PocketSdrView {
    fn render(&mut self, _window: &mut Window, _cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .size_full()
            .flex()
            .flex_col()
            .items_center()
            .justify_center()
            .bg(rgb(0x10141c))
            .text_color(white())
            .child(format!(
                "PocketSDR L1CA PRN {:02} | dop {:.1} Hz | bin {} | C/N0 {:.2} dB-Hz",
                self.prn, self.dop_hz, self.code_bin, self.cn0_dbhz
            ))
    }
}
