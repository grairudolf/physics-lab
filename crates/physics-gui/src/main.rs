//! Physics Lab — the graphical front-end.
//!
//! The whole point of the [`physics_sims::traits::Sim`] contract is that this
//! file knows nothing about any particular topic: it asks the registry for a
//! simulation, asks *that* what its parameters, numbers and shapes are, and
//! draws whatever comes back. Adding a topic to the engine adds it here for
//! free.
//!
//! Layout: a sidebar with the topic list, play controls and one slider per
//! parameter; a viewport that fits the simulation's own world bounds; a
//! readout table; and a band of time-series charts along the bottom.
//!
//! Offline by construction — the only external thing it ever touches is a
//! system font, and even that is optional (there is a bundled fallback).

use macroquad::prelude::*;

use physics_sims::registry;
use physics_sims::traits::{BodyView, Observation, Sim, SimMeta};

/// The simulation's own world vector (f64). Kept aliased so it can never be
/// confused with macroquad's screen-space `Vec2` (f32).
use physics_core::Vec2 as WVec2;

// ---------------------------------------------------------------------------
// Window
// ---------------------------------------------------------------------------

fn window_conf() -> macroquad::conf::Conf {
    macroquad::conf::Conf {
        miniquad_conf: macroquad::miniquad::conf::Conf {
            window_title: "Physics Lab".into(),
            window_width: 1280,
            window_height: 840,
            window_resizable: true,
            high_dpi: true,
            ..Default::default()
        },
        ..Default::default()
    }
}

#[macroquad::main(window_conf)]
async fn main() {
    let mut app = App::new().await;
    loop {
        app.frame();
        next_frame().await;
    }
}

// ---------------------------------------------------------------------------
// Palette
// ---------------------------------------------------------------------------

const fn c(r: u8, g: u8, b: u8, a: u8) -> Color {
    Color::from_rgba(r, g, b, a)
}

fn bg() -> Color {
    c(13, 15, 19, 255)
}
fn panel() -> Color {
    c(23, 26, 32, 255)
}
fn panel_hi() -> Color {
    c(34, 39, 48, 255)
}
fn trough() -> Color {
    c(28, 31, 38, 255)
}
fn edge() -> Color {
    c(52, 58, 70, 255)
}
fn accent() -> Color {
    c(86, 156, 255, 255)
}
fn accent_soft() -> Color {
    c(86, 156, 255, 55)
}
fn txt() -> Color {
    c(233, 236, 241, 255)
}
fn dim() -> Color {
    c(146, 154, 167, 255)
}

fn shape_color(i: usize) -> Color {
    match i % 6 {
        0 => c(86, 156, 255, 255),
        1 => c(255, 176, 82, 255),
        2 => c(118, 224, 158, 255),
        3 => c(240, 220, 90, 255),
        4 => c(255, 120, 170, 255),
        _ => c(120, 226, 232, 255),
    }
}

fn series_color(i: usize) -> Color {
    match i % 3 {
        0 => c(86, 156, 255, 255),
        1 => c(255, 176, 82, 255),
        _ => c(118, 224, 158, 255),
    }
}

// ---------------------------------------------------------------------------
// Fonts
// ---------------------------------------------------------------------------

/// System fonts tried in order. macroquad's bundled bitmap font only covers
/// Latin-1, and the simulations legitimately talk about τ, Ω, √ and ≈ — so we
/// prefer a real system font when one is available. Nothing is fetched from
/// the network, and if no candidate exists the app still runs on the bundled
/// font with the text transliterated to ASCII.
const FONT_CANDIDATES: &[&str] = &[
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/TTF/DejaVuSans.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    "/usr/share/fonts/truetype/freefont/FreeSans.ttf",
    "/usr/share/fonts/truetype/ubuntu/Ubuntu-R.ttf",
    "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf",
    "/usr/share/fonts/noto/NotoSans-Regular.ttf",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
    "/Library/Fonts/Arial.ttf",
    "C:\\Windows\\Fonts\\arial.ttf",
];

/// Map everything the bundled font cannot draw onto something it can.
fn translit(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        let rep: &str = match ch {
            'α' => "a",
            'β' => "b",
            'γ' => "g",
            'δ' => "d",
            'ε' => "e",
            'ζ' => "z",
            'η' => "eta",
            'θ' => "theta",
            'ι' => "i",
            'κ' => "k",
            'λ' => "lambda",
            'μ' => "mu",
            'ν' => "nu",
            'ξ' => "xi",
            'ο' => "o",
            'π' => "pi",
            'ρ' => "rho",
            'σ' | 'ς' => "s",
            'τ' => "tau",
            'υ' => "u",
            'φ' => "phi",
            'χ' => "chi",
            'ψ' => "psi",
            'ω' => "omega",
            'Α' => "A",
            'Β' => "B",
            'Γ' => "G",
            'Δ' => "D",
            'Ε' => "E",
            'Ζ' => "Z",
            'Η' => "Eta",
            'Θ' => "Theta",
            'Ι' => "I",
            'Κ' => "K",
            'Λ' => "Lambda",
            'Μ' => "M",
            'Ν' => "N",
            'Ξ' => "Xi",
            'Ο' => "O",
            'Π' => "Pi",
            'Ρ' => "P",
            'Σ' => "S",
            'Τ' => "Tau",
            'Υ' => "U",
            'Φ' => "Phi",
            'Χ' => "Chi",
            'Ψ' => "Psi",
            'Ω' => "Omega",
            '√' => "sqrt",
            '∞' => "inf",
            '≈' => "~=",
            '≠' => "!=",
            '≤' => "<=",
            '≥' => ">=",
            '−' | '–' | '—' => "-",
            '…' => "...",
            '→' => "->",
            '←' => "<-",
            '↑' => "^",
            '↓' => "v",
            '●' | '○' => "o",
            '■' | '□' => "[]",
            '▲' => "/\\",
            '▼' => "\\/",
            '⟨' => "<",
            '⟩' => ">",
            _ => "",
        };
        if rep.is_empty() {
            out.push(ch);
        } else {
            out.push_str(rep);
        }
    }
    out
}

/// Text drawing with a chosen font, plus the small helpers every widget needs.
struct Painter {
    font: Option<Font>,
    /// True when the bundled font is in use and text must be transliterated.
    ascii_only: bool,
}

impl Painter {
    async fn new() -> Self {
        for path in FONT_CANDIDATES {
            if let Ok(font) = load_ttf_font(path).await {
                return Self {
                    font: Some(font),
                    ascii_only: false,
                };
            }
        }
        Self {
            font: None,
            ascii_only: true,
        }
    }

    fn prepare(&self, s: &str) -> String {
        if self.ascii_only {
            translit(s)
        } else {
            s.to_string()
        }
    }

    fn width(&self, s: &str, size: f32) -> f32 {
        let t = self.prepare(s);
        measure_text(&t, self.font.as_ref(), size as u16, 1.0).width
    }

    /// Draw `s` with its *top* edge at `top`.
    fn text(&self, x: f32, top: f32, s: &str, size: f32, color: Color) {
        let t = self.prepare(s);
        if t.is_empty() {
            return;
        }
        let d = measure_text(&t, self.font.as_ref(), size as u16, 1.0);
        draw_text_ex(
            &t,
            x,
            top + d.offset_y,
            TextParams {
                font: self.font.as_ref(),
                font_size: size as u16,
                font_scale: 1.0,
                color,
                ..Default::default()
            },
        );
    }

    fn right(&self, right: f32, top: f32, s: &str, size: f32, color: Color) {
        self.text(right - self.width(s, size), top, s, size, color);
    }

    fn center(&self, cx: f32, top: f32, s: &str, size: f32, color: Color) {
        self.text(cx - self.width(s, size) * 0.5, top, s, size, color);
    }

    /// Shorten with an ellipsis so a string fits `max_w` pixels.
    fn ellipsize(&self, s: &str, max_w: f32, size: f32) -> String {
        if max_w <= 8.0 || self.width(s, size) <= max_w {
            return s.to_string();
        }
        let mut out = String::new();
        for ch in s.chars() {
            let candidate = format!("{out}{ch}…");
            if self.width(&candidate, size) > max_w {
                break;
            }
            out.push(ch);
        }
        out.push('…');
        out
    }
}

// ---------------------------------------------------------------------------
// Layout
// ---------------------------------------------------------------------------

const SIDEBAR: f32 = 340.0;
const CHART_H: f32 = 158.0;
const TOPIC_H: f32 = 22.0;
const SIM_H: f32 = 26.0;
const PARAM_H: f32 = 56.0;

struct Layout {
    sidebar: Rect,
    list: Rect,
    controls: Rect,
    params: Rect,
    view: Rect,
    charts: Rect,
    has_charts: bool,
    play: Rect,
    reset: Rect,
    step: Rect,
    speed_track: Rect,
    speed_hit: Rect,
}

fn layout(has_charts: bool) -> Layout {
    let sw = screen_width();
    let sh = screen_height();
    let sidebar_w = SIDEBAR.min(sw * 0.5);

    let sidebar = Rect::new(0.0, 0.0, sidebar_w, sh);
    let inner_w = sidebar_w - 20.0;

    let list_h = (sh * 0.32).clamp(120.0, 330.0);
    let list = Rect::new(10.0, 84.0, inner_w, list_h);

    let controls = Rect::new(10.0, list.bottom() + 26.0, inner_w, 92.0);
    let params = Rect::new(
        10.0,
        controls.bottom() + 26.0,
        inner_w,
        (sh - controls.bottom() - 46.0).max(60.0),
    );

    let chart_h = if has_charts { CHART_H.min(sh * 0.34) } else { 0.0 };
    let view = Rect::new(sidebar_w, 0.0, (sw - sidebar_w).max(60.0), sh - chart_h);
    let charts = Rect::new(sidebar_w, sh - chart_h, view.w, chart_h);

    Layout {
        play: Rect::new(controls.x, controls.y, 106.0, 30.0),
        reset: Rect::new(controls.x + 114.0, controls.y, 96.0, 30.0),
        step: Rect::new(controls.x + 218.0, controls.y, controls.w - 218.0, 30.0),
        speed_track: Rect::new(controls.x, controls.y + 58.0, controls.w, 8.0),
        speed_hit: Rect::new(controls.x, controls.y + 52.0, controls.w, 20.0),
        sidebar,
        list,
        controls,
        params,
        view,
        charts,
        has_charts,
    }
}

/// One entry of the sidebar list.
#[derive(Clone, Copy, PartialEq)]
enum Row {
    Topic(usize),
    Sim(usize),
}

// ---------------------------------------------------------------------------
// App
// ---------------------------------------------------------------------------

struct App {
    metas: Vec<SimMeta>,
    topics: Vec<String>,
    index: usize,
    sim: Box<dyn Sim>,
    painter: Painter,

    playing: bool,
    speed: f64,
    step_once: bool,
    accumulator: f64,

    list_scroll: f32,
    param_scroll: f32,
    active_slider: Option<usize>,
    active_speed: bool,
    has_charts: bool,
    font_note: String,
}

impl App {
    async fn new() -> Self {
        let painter = Painter::new().await;
        let font_note = if painter.ascii_only {
            "bundled font".to_string()
        } else {
            "system font".to_string()
        };
        let metas = registry::all_metas();
        let topics = registry::topics();
        let index = 0;
        let mut sim = registry::build(metas[index].key).expect("registry key must build");
        let speed = sim.default_speed().clamp(0.05, 4.0);
        sim.reset();

        Self {
            metas,
            topics,
            index,
            sim,
            painter,
            playing: true,
            speed,
            step_once: false,
            accumulator: 0.0,
            list_scroll: 0.0,
            param_scroll: 0.0,
            active_slider: None,
            active_speed: false,
            has_charts: false,
            font_note,
        }
    }

    fn select(&mut self, index: usize) {
        self.index = index;
        self.sim = registry::build(self.metas[index].key).expect("registry key must build");
        self.speed = self.sim.default_speed().clamp(0.05, 4.0);
        self.sim.reset();
        self.accumulator = 0.0;
        self.param_scroll = 0.0;
        self.active_slider = None;
    }

    // -- frame -------------------------------------------------------------

    fn frame(&mut self) {
        let before = layout(self.has_charts);
        self.input(&before);

        self.advance();

        let obs = self.sim.observe();
        self.has_charts = !obs.series.is_empty();
        let lay = layout(self.has_charts);

        clear_background(bg());
        self.draw_viewport(&lay);
        self.draw_readouts(&lay, &obs);
        self.draw_sidebar(&lay);
        if lay.has_charts {
            self.draw_charts(&lay, &obs);
        }
    }

    fn advance(&mut self) {
        if self.step_once {
            self.sim.step(1.0 / 60.0);
            self.step_once = false;
            return;
        }
        if !self.playing {
            return;
        }
        let dt = (get_frame_time() as f64 * self.speed).clamp(0.0, 0.25);
        self.accumulator += dt;

        const H: f64 = 1.0 / 60.0;
        let mut n = 0;
        while self.accumulator >= H && n < 6 {
            self.sim.step(H);
            self.accumulator -= H;
            n += 1;
        }
        // If we could not keep up, drop the backlog instead of spiralling.
        if self.accumulator > H {
            self.accumulator = 0.0;
        }
    }

    // -- input -------------------------------------------------------------

    fn input(&mut self, lay: &Layout) {
        if is_key_pressed(KeyCode::Escape) {
            std::process::exit(0);
        }
        if is_key_pressed(KeyCode::Space) {
            self.playing = !self.playing;
        }
        if is_key_pressed(KeyCode::R) {
            self.sim.reset();
            self.accumulator = 0.0;
        }
        if is_key_pressed(KeyCode::S) && !self.playing {
            self.step_once = true;
        }
        if is_key_pressed(KeyCode::N) {
            let n = self.metas.len();
            self.select((self.index + 1) % n);
        }
        if is_key_pressed(KeyCode::P) {
            let n = self.metas.len();
            self.select((self.index + n - 1) % n);
        }

        let mouse = { let (mx, my) = mouse_position(); vec2(mx, my) };
        let (_, wheel_y) = mouse_wheel();
        if wheel_y != 0.0 {
            if lay.list.contains(mouse) {
                self.list_scroll -= wheel_y * 42.0;
            } else if lay.params.contains(mouse) {
                self.param_scroll -= wheel_y * 42.0;
            }
        }

        let pressed = is_mouse_button_pressed(MouseButton::Left);
        let down = is_mouse_button_down(MouseButton::Left);

        // Topic list.
        if pressed && lay.list.contains(mouse) {
            for (row, y) in self.rows_with_y(lay) {
                let r = self.row_rect(lay, row, y);
                if r.contains(mouse) {
                    if let Row::Sim(i) = row {
                        self.select(i);
                    }
                    break;
                }
            }
        }

        // Parameter sliders.
        {
            let params = self.sim.params();
            let mut y = lay.params.y - self.param_scroll;
            for (i, p) in params.iter_mut().enumerate() {
                let hit = Rect::new(lay.params.x, y + 18.0, lay.params.w, 22.0);
                if pressed && hit.contains(mouse) {
                    self.active_slider = Some(i);
                }
                if self.active_slider == Some(i) && down {
                    let track = Rect::new(lay.params.x, y + 24.0, lay.params.w, 8.0);
                    let t = ((mouse.x - track.x) / track.w).clamp(0.0, 1.0) as f64;
                    p.set(p.min + t * (p.max - p.min));
                }
                y += PARAM_H;
            }
        }

        // Transport buttons.
        if pressed && lay.play.contains(mouse) {
            self.playing = !self.playing;
        }
        if pressed && lay.reset.contains(mouse) {
            self.sim.reset();
            self.accumulator = 0.0;
        }
        if pressed && lay.step.contains(mouse) && !self.playing {
            self.step_once = true;
        }

        // Speed slider.
        if pressed && lay.speed_hit.contains(mouse) {
            self.active_speed = true;
        }
        if self.active_speed && down {
            let t = ((mouse.x - lay.speed_track.x) / lay.speed_track.w).clamp(0.0, 1.0) as f64;
            self.speed = 0.05 + t * (4.0 - 0.05);
        }

        if !down {
            self.active_slider = None;
            self.active_speed = false;
        }

        self.clamp_scrolls(lay);
    }

    fn clamp_scrolls(&mut self, lay: &Layout) {
        let list_total: f32 = self.rows().iter().map(|&r| Self::row_h(r)).sum();
        let max_list = (list_total - lay.list.h).max(0.0);
        self.list_scroll = self.list_scroll.clamp(0.0, max_list);

        let params_total = self.sim.params().len() as f32 * PARAM_H;
        let max_params = (params_total - lay.params.h).max(0.0);
        self.param_scroll = self.param_scroll.clamp(0.0, max_params);
    }

    fn rows(&self) -> Vec<Row> {
        let mut out = Vec::with_capacity(self.metas.len() + self.topics.len());
        let mut last_topic: Option<&str> = None;
        for (i, m) in self.metas.iter().enumerate() {
            if last_topic != Some(m.topic) {
                if let Some(t) = self.topics.iter().position(|x| x == m.topic) {
                    out.push(Row::Topic(t));
                }
                last_topic = Some(m.topic);
            }
            out.push(Row::Sim(i));
        }
        out
    }

    fn row_h(row: Row) -> f32 {
        match row {
            Row::Topic(_) => TOPIC_H,
            Row::Sim(_) => SIM_H,
        }
    }

    /// Every row with the y it occupies inside `lay.list`.
    fn rows_with_y(&self, lay: &Layout) -> Vec<(Row, f32)> {
        let mut out = Vec::new();
        let mut y = lay.list.y - self.list_scroll;
        for row in self.rows() {
            out.push((row, y));
            y += Self::row_h(row);
        }
        out
    }

    fn row_rect(&self, lay: &Layout, row: Row, y: f32) -> Rect {
        Rect::new(lay.list.x, y, lay.list.w, Self::row_h(row))
    }

    // -- drawing -----------------------------------------------------------

    fn draw_sidebar(&mut self, lay: &Layout) {
        let p = &self.painter;
        let sb = lay.sidebar;
        draw_rectangle(sb.x, sb.y, sb.w, sb.h, panel());
        draw_line(sb.right(), 0.0, sb.right(), screen_height(), 1.0, edge());

        p.text(14.0, 12.0, "PHYSICS LAB", 21.0, txt());
        p.text(14.0, 41.0, "physics engine + simulations, fully offline", 12.0, dim());

        // ---- topic list ----
        p.text(lay.list.x, lay.list.y - 19.0, "SIMULATIONS", 11.0, accent());
        p.right(
            lay.list.right(),
            lay.list.y - 19.0,
            &format!("{}/{}", self.index + 1, self.metas.len()),
            11.0,
            dim(),
        );
        draw_rectangle(
            lay.list.x - 5.0,
            lay.list.y - 5.0,
            lay.list.w + 10.0,
            lay.list.h + 10.0,
            c(16, 18, 23, 255),
        );

        let mouse = { let (mx, my) = mouse_position(); vec2(mx, my) };
        for (row, y) in self.rows_with_y(lay) {
            let r = self.row_rect(lay, row, y);
            if r.bottom() < lay.list.y || r.top() > lay.list.bottom() {
                continue;
            }
            match row {
                Row::Topic(t) => {
                    p.text(
                        r.x + 4.0,
                        r.y + 5.0,
                        &self.topics[t].to_uppercase(),
                        11.0,
                        accent(),
                    );
                }
                Row::Sim(i) => {
                    let selected = i == self.index;
                    let hovered = r.contains(mouse);
                    if selected {
                        draw_rectangle(r.x, r.y, r.w, r.h, accent_soft());
                        draw_rectangle_lines(r.x, r.y, r.w, r.h, 1.0, accent());
                    } else if hovered {
                        draw_rectangle(r.x, r.y, r.w, r.h, panel_hi());
                    }
                    let key = self.metas[i].key;
                    let key_w = p.width(key, 11.0);
                    let title = p.ellipsize(&self.metas[i].title, r.w - 24.0 - key_w, 14.0);
                    p.text(r.x + 8.0, r.y + 5.0, &title, 14.0, txt());
                    p.right(r.x + r.w - 8.0, r.y + 7.0, key, 11.0, dim());
                }
            }
        }

        // ---- transport ----
        p.text(
            lay.controls.x,
            lay.controls.y - 19.0,
            "SIMULATION",
            11.0,
            accent(),
        );
        self.button(
            lay.play,
            if self.playing { "PAUSE  [space]" } else { "PLAY  [space]" },
            self.playing,
            true,
        );
        self.button(lay.reset, "RESET  [r]", false, false);
        self.button(
            lay.step,
            if self.playing { "STEP  [s]" } else { "STEP  [s]" },
            false,
            !self.playing,
        );

        let frac = ((self.speed - 0.05) / (4.0 - 0.05)) as f32;
        p.text(
            lay.controls.x,
            lay.controls.y + 38.0,
            &format!("speed   x{:.2} simulated s / real s", self.speed),
            12.0,
            dim(),
        );
        let tr = lay.speed_track;
        draw_rectangle(tr.x, tr.y, tr.w, tr.h, trough());
        draw_rectangle(tr.x, tr.y, tr.w * frac, tr.h, accent());
        draw_rectangle(tr.x + tr.w * frac - 2.0, tr.y - 3.0, 4.0, tr.h + 6.0, txt());
        p.text(
            lay.controls.x,
            lay.controls.y + 74.0,
            "drag the slider, or the parameter tracks below",
            11.0,
            dim(),
        );

        // ---- parameters ----
        p.text(lay.params.x, lay.params.y - 19.0, "PARAMETERS", 11.0, accent());
        let params = self.sim.params();
        let mut y = lay.params.y - self.param_scroll;
        for p_new in params.iter() {
            let r = Rect::new(lay.params.x, y, lay.params.w, PARAM_H - 8.0);
            y += PARAM_H;
            if r.bottom() < lay.params.y || r.top() > lay.params.bottom() {
                continue;
            }
            p.text(
                r.x,
                r.y,
                &p.ellipsize(p_new.label, r.w - 110.0, 13.0),
                13.0,
                txt(),
            );
            p.right(
                r.x + r.w,
                r.y,
                &format!("{} {}", fmt(p_new.value), p_new.unit),
                13.0,
                accent(),
            );

            let track = Rect::new(r.x, r.y + 24.0, r.w, 8.0);
            draw_rectangle(track.x, track.y, track.w, track.h, trough());
            let f = p_new.fraction() as f32;
            draw_rectangle(track.x, track.y, track.w * f, track.h, accent());
            draw_rectangle(
                track.x + track.w * f - 2.0,
                track.y - 3.0,
                4.0,
                track.h + 6.0,
                txt(),
            );
            p.text(track.x, track.y + 12.0, &fmt(p_new.min), 10.0, dim());
            p.right(
                track.right(),
                track.y + 12.0,
                &fmt(p_new.max),
                10.0,
                dim(),
            );
        }
    }

    fn button(&self, r: Rect, label: &str, primary: bool, enabled: bool) {
        let hovered = { let (mx, my) = mouse_position(); r.contains(vec2(mx, my)) };
        let base = if !enabled {
            c(27, 30, 37, 255)
        } else if primary {
            accent()
        } else if hovered {
            c(48, 54, 66, 255)
        } else {
            panel_hi()
        };
        draw_rectangle(r.x, r.y, r.w, r.h, base);
        draw_rectangle_lines(r.x, r.y, r.w, r.h, 1.0, edge());
        let col = if !enabled {
            c(95, 101, 112, 255)
        } else if primary {
            c(10, 15, 24, 255)
        } else {
            txt()
        };
        self.painter
            .center(r.center().x, r.y + (r.h - 13.0) * 0.5, label, 13.0, col);
    }

    fn draw_viewport(&mut self, lay: &Layout) {
        let view = lay.view;
        draw_rectangle(view.x, view.y, view.w, view.h, c(10, 11, 15, 255));

        let (wmin, wmax) = self.sim.bounds();
        let w = ((wmax.x - wmin.x) as f32).max(1e-6);
        let h = ((wmax.y - wmin.y) as f32).max(1e-6);
        let pad = 26.0;
        let scale = (((view.w - pad * 2.0) / w).min((view.h - pad * 2.0) / h)).max(1e-9);
        let ox = view.x + (view.w - w * scale) * 0.5;
        let oy = view.y + (view.h + h * scale) * 0.5;
        let min_x = wmin.x as f32;
        let min_y = wmin.y as f32;
        let map = |p: WVec2| -> Vec2 {
            Vec2::new(
                ox + (p.x as f32 - min_x) * scale,
                oy - (p.y as f32 - min_y) * scale,
            )
        };

        // ---- grid ----
        let step = nice_step(w.min(h)) as f64;
        let grid_col = c(28, 32, 40, 255);
        let axis_col = c(56, 63, 78, 255);
        let mut n = 0;
        let mut gx = (wmin.x / step).ceil() * step;
        while gx <= wmax.x && n < 400 {
            let sx = ox + (gx as f32 - min_x) * scale;
            let col = if gx.abs() < step * 1e-6 { axis_col } else { grid_col };
            draw_line(sx, view.y, sx, view.bottom(), 1.0, col);
            gx += step;
            n += 1;
        }
        let mut n = 0;
        let mut gy = (wmin.y / step).ceil() * step;
        while gy <= wmax.y && n < 400 {
            let sy = oy - (gy as f32 - min_y) * scale;
            let col = if gy.abs() < step * 1e-6 { axis_col } else { grid_col };
            draw_line(view.x, sy, view.right(), sy, 1.0, col);
            gy += step;
            n += 1;
        }

        // ---- shapes ----
        let shapes = self.sim.draw();
        let label_shapes = shapes.len() <= 16;
        for (i, s) in shapes.iter().enumerate() {
            let col = shape_color(i);
            match s {
                BodyView::Circle { centre, radius, label } => {
                    let p = map(*centre);
                    let r = (*radius as f32 * scale).max(2.5);
                    draw_circle(p.x, p.y, r, Color::new(col.r, col.g, col.b, 0.16));
                    draw_circle_lines(p.x, p.y, r, 2.0, col);
                    if label_shapes {
                        self.painter.center(p.x, p.y + r + 4.0, label, 11.0, dim());
                    }
                }
                BodyView::Line { a, b, width, label } => {
                    let pa = map(*a);
                    let pb = map(*b);
                    let t = (*width as f32 * scale).clamp(1.5, 18.0);
                    draw_line(pa.x, pa.y, pb.x, pb.y, t, col);
                    if label_shapes {
                        let mid = Vec2::new((pa.x + pb.x) * 0.5, (pa.y + pb.y) * 0.5);
                        self.painter.center(mid.x, mid.y - 16.0, label, 11.0, dim());
                    }
                }
                BodyView::Point { position, .. } => {
                    let p = map(*position);
                    draw_circle(p.x, p.y, 3.0, col);
                }
                BodyView::Path { points, label } => {
                    for pair in points.windows(2) {
                        let pa = map(pair[0]);
                        let pb = map(pair[1]);
                        draw_line(pa.x, pa.y, pb.x, pb.y, 1.7, col);
                    }
                    if label_shapes {
                        if let Some(last) = points.last() {
                            let p = map(*last);
                            self.painter.center(p.x, p.y - 18.0, label, 11.0, dim());
                        }
                    }
                }
            }
        }

        // ---- chrome ----
        let meta = self.sim.meta();
        self.painter
            .text(view.x + 14.0, 12.0, meta.title, 18.0, txt());
        self.painter
            .text(view.x + 14.0, 36.0, meta.topic, 12.0, accent());

        let status = if self.playing { "RUNNING" } else { "PAUSED" };
        let status_col = if self.playing {
            c(118, 224, 158, 255)
        } else {
            c(255, 176, 82, 255)
        };
        let s = format!("{status}   t = {} s", fmt(self.sim.time()));
        let sw = self.painter.width(&s, 13.0);
        draw_rectangle(
            view.right() - sw - 26.0,
            10.0,
            sw + 16.0,
            22.0,
            c(18, 20, 26, 220),
        );
        self.painter
            .right(view.right() - 14.0, 14.0, &s, 13.0, status_col);

        let eq = self.painter.ellipsize(meta.equations, view.w - 40.0, 12.0);
        self.painter
            .text(view.x + 14.0, view.bottom() - 24.0, &eq, 12.0, dim());
        self.painter.right(
            view.right() - 14.0,
            view.bottom() - 44.0,
            &format!(
                "space play/pause · r reset · s step · n/p switch · wheel scroll · {}",
                self.font_note
            ),
            11.0,
            c(104, 111, 124, 255),
        );
    }

    fn draw_readouts(&mut self, lay: &Layout, obs: &Observation) {
        let view = lay.view;
        let n = obs.readouts.len();
        if n == 0 || view.w < 240.0 {
            return;
        }
        let row_h = 19.0;
        let w = 346.0f32.min(view.w - 28.0);
        let x = view.right() - w - 10.0;
        let y = 44.0;
        let max_rows = (((view.h - y - 34.0) / row_h).floor()).max(0.0) as usize;
        let shown = n.min(max_rows.max(1));
        let h = 34.0 + shown as f32 * row_h + 8.0;

        draw_rectangle(x, y, w, h, c(17, 19, 25, 232));
        draw_rectangle_lines(x, y, w, h, 1.0, edge());

        self.painter.text(x + 10.0, y + 9.0, "READOUTS", 11.0, accent());
        self.painter.right(
            x + w - 10.0,
            y + 9.0,
            &format!("{} values", n),
            11.0,
            dim(),
        );

        for (i, r) in obs.readouts.iter().take(shown).enumerate() {
            let ry = y + 34.0 + i as f32 * row_h;
            let value = if r.unit.is_empty() {
                fmt(r.value)
            } else {
                format!("{} {}", fmt(r.value), r.unit)
            };
            let vw = self.painter.width(&value, 13.0);
            let label = self.painter.ellipsize(r.label, w - 30.0 - vw, 13.0);
            self.painter.text(x + 10.0, ry, &label, 13.0, dim());
            self.painter.right(x + w - 10.0, ry, &value, 13.0, txt());
        }
        if n > shown {
            self.painter.text(
                x + 10.0,
                y + h - 16.0,
                &format!("+{} more (see the CLI table)", n - shown),
                11.0,
                dim(),
            );
        }
    }

    fn draw_charts(&mut self, lay: &Layout, obs: &Observation) {
        let band = lay.charts;
        draw_rectangle(band.x, band.y, band.w, band.h, panel());
        draw_line(band.x, band.y, band.right(), band.y, 1.0, edge());
        self.painter
            .text(band.x + 12.0, band.y + 8.0, "TIME SERIES", 11.0, accent());

        let series: Vec<(String, Vec<f64>)> = obs.series.clone();
        if series.is_empty() {
            self.painter
                .text(band.x + 12.0, band.y + 30.0, "no series", 13.0, dim());
            return;
        }
        let n = series.len().min(3);
        let each = (band.w - 16.0) / n as f32;
        for (i, (label, data)) in series.iter().take(n).enumerate() {
            let r = Rect::new(
                band.x + 8.0 + i as f32 * each,
                band.y + 28.0,
                each - 12.0,
                band.h - 40.0,
            );
            draw_chart(&self.painter, r, label, data, series_color(i));
        }
        if series.len() > 3 {
            self.painter.right(
                band.right() - 8.0,
                band.y + 8.0,
                &format!("+{} more", series.len() - 3),
                11.0,
                dim(),
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Chart
// ---------------------------------------------------------------------------

fn draw_chart(p: &Painter, r: Rect, label: &str, data: &[f64], col: Color) {
    draw_rectangle_lines(r.x, r.y, r.w, r.h, 1.0, edge());
    p.text(r.x + 6.0, r.y + 5.0, label, 12.0, col);

    if data.is_empty() {
        p.text(r.x + 6.0, r.y + r.h * 0.5, "no samples yet", 12.0, dim());
        return;
    }

    let finite: Vec<f64> = data.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        p.text(r.x + 6.0, r.y + r.h * 0.5, "no finite samples", 12.0, dim());
        return;
    }
    let lo = finite.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = finite.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    // A conserved quantity should read as a flat line, not as round-off noise.
    let mag = hi.abs().max(lo.abs()).max(1.0);
    if (hi - lo) / mag < 1e-9 {
        let mid = r.y + r.h * 0.5;
        draw_line(r.x + 4.0, mid, r.right() - 4.0, mid, 2.0, col);
        p.text(
            r.x + 8.0,
            mid - 18.0,
            &format!("constant at {}", fmt(lo)),
            12.0,
            dim(),
        );
        p.right(r.right() - 8.0, r.bottom() - 18.0, &format!("n={}", data.len()), 11.0, dim());
        return;
    }

    let span = (hi - lo).max(1e-12);
    let cols = (r.w as usize).max(3);
    let inner_h = r.h - 34.0;
    let top = r.y + 24.0;
    let mut prev: Option<Vec2> = None;
    for c in 0..cols {
        let idx = c * (data.len() - 1) / (cols - 1);
        let v = data[idx];
        if !v.is_finite() {
            prev = None;
            continue;
        }
        let f = ((v - lo) / span) as f32;
        let x = r.x + 4.0 + (c as f32 / (cols - 1) as f32) * (r.w - 8.0);
        let y = top + (1.0 - f.clamp(0.0, 1.0)) * inner_h;
        let pt = Vec2::new(x, y);
        if let Some(q) = prev {
            draw_line(q.x, q.y, pt.x, pt.y, 2.0, col);
        }
        prev = Some(pt);
    }

    p.right(r.right() - 6.0, r.y + 5.0, &fmt(hi), 11.0, dim());
    p.right(
        r.right() - 6.0,
        top + inner_h + 4.0,
        &fmt(lo),
        11.0,
        dim(),
    );
    p.text(
        r.x + 6.0,
        top + inner_h + 4.0,
        &format!("n={}", data.len()),
        11.0,
        c(104, 111, 124, 255),
    );
}

// ---------------------------------------------------------------------------
// Small helpers
// ---------------------------------------------------------------------------

/// A "nice" axis step (1, 2 or 5 × 10ᵏ) near `range / 7`.
fn nice_step(range: f32) -> f32 {
    if !(range.is_finite() && range > 0.0) {
        return 1.0;
    }
    let raw = range / 7.0;
    let pow = 10f32.powf(raw.log10().floor());
    let n = raw / pow;
    let m = if n < 1.5 {
        1.0
    } else if n < 3.5 {
        2.0
    } else if n < 7.5 {
        5.0
    } else {
        10.0
    };
    m * pow
}

/// 6 significant digits, or scientific notation when decimals stop being
/// readable — the same rule the CLI uses.
fn fmt(v: f64) -> String {
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let a = v.abs();
    if a != 0.0 && (a < 1e-4 || a >= 1e6) {
        return format!("{v:.4e}");
    }
    let s = format!("{v:.6}");
    let t = s.trim_end_matches('0').trim_end_matches('.');
    if t.is_empty() || t == "-" {
        "0".into()
    } else {
        t.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fmt_is_readable_at_both_extremes() {
        assert_eq!(fmt(1.5), "1.5");
        assert_eq!(fmt(0.0), "0");
        assert_eq!(fmt(1.0 / 3.0), "0.333333");
        assert_eq!(fmt(1e-6), "1.0000e-6");
        assert_eq!(fmt(2.5e9), "2.5000e9");
        assert_eq!(fmt(f64::NAN), "nan");
        assert_eq!(fmt(f64::INFINITY), "inf");
        assert_ne!(fmt(1e-9), "0");
    }

    #[test]
    fn nice_steps_are_one_two_or_five_times_a_power_of_ten() {
        for range in [0.001_f32, 0.5, 1.0, 7.0, 42.0, 1000.0, 1e6] {
            let s = nice_step(range);
            assert!(s > 0.0 && s.is_finite(), "step for {range} is {s}");
            let n = s / 10f32.powf(s.log10().floor());
            assert!(
                (n - 1.0).abs() < 1e-4
                    || (n - 2.0).abs() < 1e-4
                    || (n - 5.0).abs() < 1e-4
                    || (n - 10.0).abs() < 1e-4,
                "step {s} for range {range} is not a 1/2/5 step"
            );
        }
    }

    #[test]
    fn nice_step_is_never_zero_or_negative() {
        assert!(nice_step(0.0) > 0.0);
        assert!(nice_step(-5.0) > 0.0);
        assert!(nice_step(f32::NAN) > 0.0);
        assert!(nice_step(f32::INFINITY) > 0.0);
    }

    #[test]
    fn transliteration_covers_the_symbols_the_simulations_use() {
        // These are exactly the characters macroquad's bundled font lacks.
        for s in [
            "Time constant τ",
            "Equivalent resistance Ω",
            "rms theory √(2kT/m)",
            "η = 1 − T_c/T_h",
            "θ̈ = −(g/L) sin θ",
            "γ = 1.4 … and π ≈ 3.14",
            "v →∞  a ≤ b  c ≠ d",
        ] {
            let out = translit(s);
            for ch in out.chars() {
                assert!(
                    !matches!(ch, '√' | '∞' | '≈' | '≠' | '≤' | '≥' | 'τ' | 'Ω' | 'θ' | 'γ' | 'π' | 'η' | '−'),
                    "`{s}` still contains `{ch}` after transliteration"
                );
            }
        }
    }

    #[test]
    fn transliteration_leaves_plain_ascii_alone() {
        assert_eq!(translit("Projectile motion 42"), "Projectile motion 42");
        assert_eq!(translit(""), "");
    }

    #[test]
    fn transliteration_is_stable_and_lossless_for_supported_glyphs() {
        // Characters the bundled font *does* have must survive untouched.
        assert_eq!(translit("m² × 45° ± 0.5 · ½"), "m² × 45° ± 0.5 · ½");
    }

    #[test]
    fn row_heights_are_positive() {
        assert!(App::row_h(Row::Topic(0)) > 0.0);
        assert!(App::row_h(Row::Sim(0)) > 0.0);
    }
}
