// Written for solidcorex. Apache-2.0.
//! The case browser (PF6131, Brett 12-20): a window over the view, opened from the case
//! button, holding a scrollable grid of cards, one per case: a preview picture of its default
//! body, its name, its one-line description (the script's `describe`) and small marks for its
//! test points (how many, how many known failures, how many where scx is ahead of the pin).
//! A filter box at the top keeps the cards whose name or description holds every word typed;
//! the arrow keys move between cards, and Esc or a click outside closes the window with the
//! case unchanged.
//!
//! The case's test points are in the same window (PF6131 part 2, Brett 12-20; they replace the
//! side panel's list): a click on a case (or Enter) shows its page, its test points as cards
//! (a preview picture of the body at the point, the point's name, its expected standing
//! `match`, `ahead` or `known PFxxxx`, and its values apart from the defaults); a click on a
//! point (or Enter) opens the case at that point, as picking it in the list did; "Open at
//! defaults" opens the case at its defaults (parameters reset, the case shown included); Esc
//! goes back to the cases. The side panel's "test points" button opens the window on the
//! case shown. A click on a point within a double-click's time of its page opening is not
//! taken: it is the second click of a double-click on the case (or the button), not a pick.
//!
//! # Previews
//!
//! A preview is drawn from the case's default body ([`crate::thumb`]), which costs a kernel
//! build, so the window never builds them all on opening. They come, in this order:
//! - built in: the publish (coord/lab-view-serve.sh) runs `lab-preview` over the published
//!   cases once and builds the page and the Windows program with the pictures beside them
//!   (`SCX_LAB_PREVIEWS`, [`crate::PREVIEWS`]);
//! - from the server connected to: its case list carries each case's picture, made by the
//!   same publish ([`crate::server::previews_of`]);
//! - otherwise (a cases folder's script, an edited copy, an older server or an unpublished
//!   build) a placeholder, natively too (12-21 review): a build may never end (PF6203's
//!   meshes), and the window starts none it could not stop.
//!
//! A picture is only of a body built whole ([`crate::thumb::whole`]): a point whose operation
//! failed, or whose mesh is missing a face, has a placeholder saying so, not a fragment.
//!
//! A point's picture is drawn the same way at its values and mode, smaller, and built in by
//! the same publish; the server sends only the cases' pictures (a viewer of the publish has
//! the points' built in), and a file is decoded only when its card is first drawn. Every
//! picture is held by a key naming what it was drawn from (a case's by its script's mark
//! [`crate::pin::script_mark`], a point's by [`point_key`]), so a picture is only ever shown
//! for the script and point it was drawn from.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Arc;

use egui::{Color32, RichText};

/// One card of the browser: a case as listed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Card {
    /// The case's name.
    pub name: Arc<str>,
    /// Its script's mark: the key of its preview.
    pub mark: String,
    /// Its one-line description (the script's `describe`), or why the script does not load.
    pub about: String,
    /// Its test points: how many, and how many are known failures and how many scx is
    /// ahead of the pin on (0 for a case without a points file).
    pub points: usize,
    /// The known failures among them.
    pub known: usize,
    /// The points scx is ahead of the pin on (`ahead`, and `truth` points: PF6093).
    pub ahead: usize,
}

impl Card {
    /// The card of the case `name` with script `source` and test points file text `points`.
    /// The script is loaded (no kernel build) for its description.
    #[must_use]
    pub fn of(name: &Arc<str>, source: &str, points: Option<&str>) -> Self {
        let about = match scx_lab::load(source, &scx_lab::Point::new()) {
            Ok(c) => first_line(&c.about),
            Err(e) => format!("script error: {}", first_line(&e.message)),
        };
        let list = crate::points::Points::load(points);
        let (mut known, mut ahead) = (0, 0);
        for p in list.list() {
            match p.expect {
                scx_lab::points::Expect::Known(_) => known += 1,
                // a truth the pin misses (PF6093): scx is ahead of the pin there too
                scx_lab::points::Expect::Ahead | scx_lab::points::Expect::Truth(_) => ahead += 1,
                scx_lab::points::Expect::Match => {}
            }
        }
        Self {
            name: name.clone(),
            mark: crate::pin::script_mark(source),
            about,
            points: list.list().len(),
            known,
            ahead,
        }
    }

    /// Whether the card holds every word of `query` (case aside) in its name or description;
    /// an underscore in the name counts as a space, so `two cyl` finds `two_cylinders`.
    #[must_use]
    pub fn matches(&self, query: &str) -> bool {
        let hay = format!(
            "{} {} {}",
            self.name,
            self.name.replace('_', " "),
            self.about
        )
        .to_lowercase();
        query
            .split_whitespace()
            .all(|w| hay.contains(&w.to_lowercase()))
    }

    /// The marks under the description, in a few words: `12 points, 3 known, 1 ahead`, or
    /// `no test points`.
    #[must_use]
    pub fn marks(&self) -> String {
        if self.points == 0 {
            return "no test points".to_string();
        }
        let mut out = format!(
            "{} point{}",
            self.points,
            if self.points == 1 { "" } else { "s" }
        );
        if self.known > 0 {
            let _ = write!(out, ", {} known", self.known);
        }
        if self.ahead > 0 {
            let _ = write!(out, ", {} ahead", self.ahead);
        }
        out
    }
}

/// The first line of `text`, trimmed.
fn first_line(text: &str) -> String {
    text.lines().next().unwrap_or_default().trim().to_string()
}

/// The cards of `list` with the test points `points`, in the list's order.
#[must_use]
pub fn cards(list: &[crate::Offered], points: &crate::PointsText) -> Vec<Card> {
    list.iter()
        .map(|(name, source)| Card::of(name, source, points.get(&**name).map(|t| &**t)))
        .collect()
}

/// The indices of the cards that `query` keeps ([`Card::matches`]), in order.
#[must_use]
pub fn filter(cards: &[Card], query: &str) -> Vec<usize> {
    cards
        .iter()
        .enumerate()
        .filter(|(_, c)| c.matches(query))
        .map(|(i, _)| i)
        .collect()
}

/// A move of the marked card by a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Move {
    /// The card before.
    Back,
    /// The card after.
    On,
    /// The card above (a row back).
    Up,
    /// The card below (a row on).
    Down,
}

/// The card marked after `m` among the cards `shown` (indices into the cards, in grid order,
/// `columns` to a row), from the marked card `at` (a card index). With no card marked, or the
/// marked one filtered out, any move marks the first shown; a move off the grid stays at its
/// edge. `None` when nothing is shown.
#[must_use]
pub fn step(shown: &[usize], at: Option<usize>, m: Move, columns: usize) -> Option<usize> {
    let last = shown.len().checked_sub(1)?;
    let Some(pos) = at.and_then(|a| shown.iter().position(|&s| s == a)) else {
        return shown.first().copied();
    };
    let columns = columns.max(1);
    let to = match m {
        Move::Back => pos.saturating_sub(1),
        Move::On => (pos + 1).min(last),
        Move::Up => pos.checked_sub(columns).unwrap_or(pos),
        Move::Down => {
            if pos + columns <= last {
                pos + columns
            } else {
                pos
            }
        }
    };
    shown.get(to).copied()
}

/// The card Enter opens: the marked one where it is shown, else the first shown.
#[must_use]
pub fn chosen(shown: &[usize], at: Option<usize>) -> Option<usize> {
    at.filter(|a| shown.contains(a))
        .or_else(|| shown.first().copied())
}

/// Where a card's preview comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Found {
    /// A picture file made for its script (built in, or the server's).
    File(Arc<[u8]>),
    /// None: a placeholder (nothing is built here for a picture).
    Placeholder,
}

/// Where the preview keyed `key` comes from: a file of `files`, else a placeholder.
#[must_use]
pub fn found(files: &BTreeMap<String, Arc<[u8]>>, key: &str) -> Found {
    match files.get(key) {
        Some(f) => Found::File(f.clone()),
        None => Found::Placeholder,
    }
}

/// The pictures built in ([`crate::PREVIEWS`]), by key: each bundled case's picture (its
/// script's mark) and its test points' ([`point_key`]). A key names the script (and point) it
/// was drawn from, so a picture of another one is never asked for.
#[must_use]
pub fn built_in() -> BTreeMap<String, Arc<[u8]>> {
    crate::PREVIEWS
        .iter()
        .map(|&(_, key, file)| (key.to_string(), Arc::from(file)))
        .collect()
}

/// The key of the picture of test point `p` of the script marked `mark`: the mark of the
/// script's mark, the point's mode and its values (exactly, each number's shortest exact
/// form), as 16 hex digits. Another value, mode or script is another key.
#[must_use]
pub fn point_key(mark: &str, p: &scx_lab::points::TestPoint) -> String {
    let mut text = format!("{mark}\n{}\n", p.mode.name());
    for (k, v) in &p.values {
        let _ = match v {
            scx_lab::Value::Num(x) => writeln!(text, "{k}={x:?}"),
            scx_lab::Value::Text(s) => writeln!(text, "{k}={s:?}"),
        };
    }
    crate::pin::script_mark(&text)
}

/// A point's values as the browser lists them: those apart from the case's `defaults`, as
/// `name value` (numbers as the details write them), and the mode where it is Prove; or
/// `defaults`.
#[must_use]
pub fn values_text(p: &scx_lab::points::TestPoint, defaults: &scx_lab::Point) -> String {
    let mut out: Vec<String> = p
        .values
        .iter()
        .filter(|(k, v)| defaults.get(*k) != Some(*v))
        .map(|(k, v)| match v {
            scx_lab::Value::Num(x) => format!("{k} {}", crate::about::num(*x)),
            scx_lab::Value::Text(s) => format!("{k} {s}"),
        })
        .collect();
    if p.mode != scx_lab::Mode::Sample {
        out.push(p.mode.name().to_string());
    }
    if out.is_empty() {
        "defaults".to_string()
    } else {
        out.join(", ")
    }
}

/// A point's expected standing in a word or two, and whether it is a known failure: `match`,
/// `ahead`, `truth` (PF6093), `known PF1234`.
#[must_use]
pub fn status_word(p: &scx_lab::points::TestPoint) -> (String, bool) {
    use scx_lab::points::Expect;
    match &p.expect {
        Expect::Match => ("match".to_string(), false),
        Expect::Ahead => ("ahead".to_string(), false),
        Expect::Truth(_) => ("truth".to_string(), false),
        Expect::Known(_) => (
            format!(
                "known{}",
                p.row.as_ref().map_or_else(String::new, |r| format!(" {r}"))
            ),
            true,
        ),
    }
}

/// The bytes of the standard base64 text `text` (padding optional, no line breaks).
///
/// # Errors
///
/// Where a character is not of the alphabet or the length cannot be base64's.
pub fn base64(text: &str) -> Result<Vec<u8>, String> {
    let digit = |c: u8| -> Result<u32, String> {
        Ok(match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            _ => return Err(format!("{:?} is not a base64 digit", char::from(c))),
        }
        .into())
    };
    let body = text.trim_end_matches('=').as_bytes();
    if body.len() % 4 == 1 {
        return Err("not a base64 length".to_string());
    }
    let mut out = Vec::with_capacity(body.len() * 3 / 4);
    for chunk in body.chunks(4) {
        let mut v: u32 = 0;
        for &c in chunk {
            v = (v << 6) | digit(c)?;
        }
        // a chunk of n digits holds n * 6 bits, of which the whole bytes are kept
        v <<= 6 * (4 - chunk.len());
        let bytes = v.to_be_bytes();
        out.extend_from_slice(bytes.get(1..chunk.len()).unwrap_or_default());
    }
    Ok(out)
}

/// A picture as the window holds it.
enum Slot {
    /// Ready to draw.
    Ready(egui::TextureHandle),
    /// None: why (shown on the placeholder).
    None(String),
}

/// The previews: the files made (built in and the server's) and the pictures made ready to
/// draw, by key (a script's mark, a point's key). A file is decoded only when its card is
/// first drawn.
pub struct Previews {
    files: BTreeMap<String, Arc<[u8]>>,
    slots: BTreeMap<String, Slot>,
}

impl Default for Previews {
    fn default() -> Self {
        Self {
            files: built_in(),
            slots: BTreeMap::new(),
        }
    }
}

impl Previews {
    /// The cases' source changed: the pictures held become the built-in ones with `server`'s
    /// (by key; none for the built-in cases) laid over them, and every slot is made again, so
    /// no picture of an earlier server is left.
    pub fn source(&mut self, server: BTreeMap<String, Arc<[u8]>>) {
        self.files = built_in();
        self.files.extend(server);
        self.slots.clear();
    }

    /// The slot of `key`, made on first asking: its file decoded, or a placeholder.
    fn slot(&mut self, ctx: &egui::Context, key: &str) -> &Slot {
        self.slots
            .entry(key.to_string())
            .or_insert_with(|| match found(&self.files, key) {
                Found::File(bytes) => match crate::thumb::decode(&bytes) {
                    Ok(p) => Slot::Ready(texture(ctx, key, &p)),
                    Err(why) => Slot::None(why),
                },
                Found::Placeholder => Slot::None("no preview".to_string()),
            })
    }
}

fn texture(ctx: &egui::Context, key: &str, p: &crate::thumb::Picture) -> egui::TextureHandle {
    let image = egui::ColorImage::from_rgba_unmultiplied([p.width, p.height], &p.rgba);
    ctx.load_texture(
        format!("preview {key}"),
        image,
        egui::TextureOptions::LINEAR,
    )
}

/// A case's page in the browser (PF6131 part 2): its test points, each a card.
#[derive(Debug)]
struct Page {
    /// The case (a card index).
    case: usize,
    /// Its points, its parameters' defaults, and why the points file does not read, if not.
    points: Vec<scx_lab::points::TestPoint>,
    defaults: scx_lab::Point,
    error: Option<String>,
    /// The point marked by the keys, and whether to bring it into sight.
    at: Option<usize>,
    reveal: bool,
    /// The time (egui's) the page was first shown, set on that frame.
    opened: Option<f64>,
    /// The start of the latest press seen while the page is shown.
    press: Option<f64>,
}

impl Page {
    fn of(case: usize, source: &str, points: Option<&str>, current: Option<usize>) -> Self {
        let file = crate::points::Points::load(points);
        let defaults = scx_lab::load(source, &scx_lab::Point::new()).map_or_else(
            |_| BTreeMap::new(),
            |c| {
                c.params
                    .iter()
                    .map(|p| (p.name.clone(), p.default.clone()))
                    .collect()
            },
        );
        Self {
            case,
            points: file.list().to_vec(),
            defaults,
            error: file.error,
            at: current,
            reveal: current.is_some(),
            opened: None,
            press: None,
        }
    }
}

/// The browser's own state while open: the filter text, the card marked by the keys, whether
/// the view should bring it into sight, and the case whose points are shown, if one is.
#[derive(Debug, Default)]
pub struct Picker {
    /// The filter box's text.
    pub query: String,
    /// The card marked (a card index), if any.
    pub at: Option<usize>,
    /// The marked card was moved by a key: scrolled into sight on the next frame.
    reveal: bool,
    /// The window has been drawn once (the filter box is given the keys on its first frame).
    shown: bool,
    /// The case whose test points are listed.
    page: Option<Page>,
}

impl Picker {
    /// The cases offered were replaced (a server's list, the cases folder): the case page
    /// shown and the card marked were of the old ones, so back to the cards, none marked.
    pub fn renewed(&mut self) {
        self.page = None;
        self.at = None;
    }

    /// The browser opened on the case `current` (marked, and brought into sight).
    #[must_use]
    pub fn on(current: Option<usize>) -> Self {
        Self {
            query: String::new(),
            at: current,
            reveal: true,
            shown: false,
            page: None,
        }
    }

    /// The browser opened on the test points of the case `case` (`source`, points file text
    /// `points`), the point `point` marked.
    #[must_use]
    pub fn on_points(
        case: usize,
        source: &str,
        points: Option<&str>,
        point: Option<usize>,
    ) -> Self {
        Self {
            page: Some(Page::of(case, source, points, point)),
            ..Self::on(Some(case))
        }
    }

    /// The case whose points are listed, if any.
    #[must_use]
    pub fn page(&self) -> Option<usize> {
        self.page.as_ref().map(|p| p.case)
    }
}

/// What the browser's frame ended in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// Still open.
    Open,
    /// Closed with the case unchanged.
    Closed,
    /// The card at this index was chosen: open its case at its defaults.
    Chosen(usize),
    /// The case at the first index at its test point at the second: open it there.
    Point(usize, usize),
}

/// A case card's size, a point card's, and the gap between cards.
const CARD: egui::Vec2 = egui::vec2(
    crate::thumb::WIDTH as f32 + 12.0,
    crate::thumb::HEIGHT as f32 + 62.0,
);
const POINT_CARD: egui::Vec2 = egui::vec2(
    crate::thumb::POINT_WIDTH as f32 + 12.0,
    crate::thumb::POINT_HEIGHT as f32 + 62.0,
);
const GAP: f32 = 8.0;

/// The keys of a frame: the moves, Enter and Esc (taken before the filter box sees them; it
/// keeps the typing; Esc only on a case's page, where it goes back to the cases).
fn keys(ctx: &egui::Context, page: bool) -> (Vec<Move>, bool, bool) {
    ctx.input_mut(|i| {
        let mut m = Vec::new();
        for (key, mv) in [
            (egui::Key::ArrowLeft, Move::Back),
            (egui::Key::ArrowRight, Move::On),
            (egui::Key::ArrowUp, Move::Up),
            (egui::Key::ArrowDown, Move::Down),
        ] {
            while i.consume_key(egui::Modifiers::NONE, key) {
                m.push(mv);
            }
        }
        let enter = i.consume_key(egui::Modifiers::NONE, egui::Key::Enter);
        let back = page && i.consume_key(egui::Modifiers::NONE, egui::Key::Escape);
        (m, enter, back)
    })
}

/// Columns of cards `card` wide that fit in most of the window, from 1 to `most`, and the
/// width they take.
fn columns(ctx: &egui::Context, card: egui::Vec2, most: usize) -> (usize, f32) {
    let screen = ctx.content_rect();
    let n =
        (((screen.width() * 0.9 - 32.0 + GAP) / (card.x + GAP)).floor() as usize).clamp(1, most);
    (n, n as f32 * (card.x + GAP) - GAP)
}

/// Draws the browser over the window: `cards` with the scripts `list` (in the same order) and
/// the test points `points`, the case shown `current` highlighted and on its page the point
/// shown `current_point`.
pub fn ui(
    ctx: &egui::Context,
    state: &mut Picker,
    cards: &[Card],
    list: &[crate::Offered],
    points: &crate::PointsText,
    current: Option<usize>,
    current_point: Option<usize>,
    previews: &mut Previews,
) -> Outcome {
    let (cols, width) = columns(ctx, CARD, 5);
    let (keys_moved, enter, back) = keys(ctx, state.page.is_some());
    let mut outcome = Outcome::Open;
    let mut open_page = None;
    let mut leave_page = back;
    if back {
        state.page = None;
        state.reveal = true;
    }
    let max_h = (ctx.content_rect().height() * 0.7).max(CARD.y + 8.0);
    let modal = egui::Modal::new(egui::Id::unique("case browser")).show(ctx, |ui| {
        ui.set_width(width);
        if let Some(page) = &mut state.page {
            let (pcols, _) = columns(ctx, POINT_CARD, 8);
            let pcols = pcols
                .min(((width + GAP) / (POINT_CARD.x + GAP)) as usize)
                .max(1);
            let shown: Vec<usize> = (0..page.points.len()).collect();
            for m in &keys_moved {
                page.at = step(&shown, page.at, *m, pcols);
                page.reveal = true;
            }
            if enter {
                outcome = page
                    .at
                    .filter(|a| *a < page.points.len())
                    .map_or(Outcome::Chosen(page.case), |a| Outcome::Point(page.case, a));
            }
            let is_current = current == Some(page.case);
            match page_ui(
                ui,
                ctx,
                page,
                cards,
                list,
                is_current.then_some(current_point).flatten(),
                pcols,
                max_h,
                previews,
            ) {
                PageAct::Stay => {}
                PageAct::Back => leave_page = true,
                PageAct::Out(o) => outcome = o,
            }
            return;
        }
        let shown = filter(cards, &state.query);
        for m in &keys_moved {
            state.at = step(&shown, state.at, *m, cols);
            state.reveal = true;
        }
        if enter && let Some(i) = chosen(&shown, state.at) {
            open_page = Some(i);
        }
        ui.horizontal(|ui| {
            ui.heading("Cases");
            ui.label(
                RichText::new(format!("{} of {}", shown.len(), cards.len()))
                    .small()
                    .weak(),
            );
        });
        let filter_box = ui.add(
            egui::TextEdit::singleline(&mut state.query)
                .hint_text("filter by name or description")
                .desired_width(f32::INFINITY),
        );
        if !state.shown {
            filter_box.request_focus();
            state.shown = true;
        }
        ui.label(
            RichText::new(
                "a click shows a case's test points; arrows move, Enter shows, Esc closes",
            )
            .small()
            .weak(),
        );
        ui.add_space(4.0);
        egui::ScrollArea::vertical()
            .id_salt("cases")
            .max_height(max_h)
            // the modal's area would otherwise keep it to the height it first had
            .min_scrolled_height(max_h)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                if shown.is_empty() {
                    ui.label(RichText::new("no case matches the filter").italics());
                }
                ui.spacing_mut().item_spacing = egui::vec2(GAP, GAP);
                for row in shown.chunks(cols) {
                    ui.horizontal(|ui| {
                        for &i in row {
                            let Some(card) = cards.get(i) else {
                                continue;
                            };
                            let r = card_ui(
                                ui,
                                i,
                                card,
                                previews.slot(ctx, &card.mark),
                                current == Some(i),
                                state.at == Some(i),
                            );
                            if r.clicked() {
                                open_page = Some(i);
                            }
                            if state.reveal && state.at == Some(i) {
                                r.scroll_to_me(None);
                            }
                        }
                    });
                }
            });
        state.reveal = false;
    });
    if leave_page {
        state.page = None;
        state.reveal = true;
    }
    if let Some(i) = open_page.filter(|_| outcome == Outcome::Open)
        && let Some((name, source)) = list.get(i)
    {
        state.at = Some(i);
        state.page = Some(Page::of(
            i,
            source,
            points.get(&**name).map(|t| &**t),
            (current == Some(i)).then_some(current_point).flatten(),
        ));
    }
    if outcome == Outcome::Open && !leave_page && modal.should_close() {
        outcome = Outcome::Closed;
    }
    outcome
}

/// What a case's page did this frame.
enum PageAct {
    Stay,
    Back,
    Out(Outcome),
}

/// A case's page: back to the cases, the case's picture, name, description and its
/// open-at-defaults button, then its test points as cards (picture, name, standing, values).
#[allow(clippy::too_many_arguments)]
fn page_ui(
    ui: &mut egui::Ui,
    ctx: &egui::Context,
    page: &mut Page,
    cards: &[Card],
    list: &[crate::Offered],
    current_point: Option<usize>,
    cols: usize,
    max_h: f32,
    previews: &mut Previews,
) -> PageAct {
    let mut act = PageAct::Stay;
    let (Some(card), Some(_)) = (cards.get(page.case), list.get(page.case)) else {
        return PageAct::Back;
    };
    // a click on a point counts only if its press began a double-click's time after the
    // page opened: the second click of a double-click on the case is not a pick
    let now = ctx.input(|i| i.time);
    let opened = *page.opened.get_or_insert(now);
    let delay = ctx.options(|o| o.input_options.max_double_click_delay);
    // the frame of the latest primary press on the page, kept here: egui forgets a press's
    // start on its release, which may come in the press's own frame; a release with no press
    // seen on the page (pressed before it opened) is too soon
    if ctx.input(|i| i.pointer.button_pressed(egui::PointerButton::Primary)) {
        page.press = Some(now);
    }
    let press = page.press;
    if !ctx.input(|i| i.pointer.primary_down()) {
        page.press = None;
    }
    ui.horizontal(|ui| {
        if ui
            .button("\u{2190} all cases")
            .on_hover_text("back to the cases (Esc)")
            .clicked()
        {
            act = PageAct::Back;
        }
        ui.heading(&*card.name);
        ui.label(RichText::new(card.marks()).small().weak());
    });
    ui.label(RichText::new(&card.about).small());
    ui.horizontal(|ui| {
        if ui
            .button("Open at defaults")
            .on_hover_text("the case with every parameter at its default (Enter, with no point marked)")
            .clicked()
            && !too_soon(opened, press, delay)
        {
            act = PageAct::Out(Outcome::Chosen(page.case));
        }
        ui.label(
            RichText::new("or a test point: a click opens the case there; arrows move, Enter opens, Esc goes back")
                .small()
                .weak(),
        );
    });
    if let Some(e) = &page.error {
        ui.colored_label(Color32::LIGHT_RED, e);
    }
    ui.add_space(4.0);
    let mark = card.mark.clone();
    egui::ScrollArea::vertical()
        .id_salt("points")
        .max_height(max_h)
        .min_scrolled_height(max_h)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            if page.points.is_empty() {
                ui.label(RichText::new("this case has no test points").italics());
            }
            ui.spacing_mut().item_spacing = egui::vec2(GAP, GAP);
            let all: Vec<usize> = (0..page.points.len()).collect();
            for row in all.chunks(cols) {
                ui.horizontal(|ui| {
                    for &j in row {
                        let Some(p) = page.points.get(j) else {
                            continue;
                        };
                        let key = point_key(&mark, p);
                        let (status, known) = status_word(p);
                        let r = point_ui(
                            ui,
                            j,
                            previews.slot(ctx, &key),
                            p,
                            &status,
                            known,
                            &values_text(p, &page.defaults),
                            current_point == Some(j),
                            page.at == Some(j),
                        );
                        if r.clicked() && !too_soon(opened, press, delay) {
                            act = PageAct::Out(Outcome::Point(page.case, j));
                        }
                        if page.reveal && page.at == Some(j) {
                            r.scroll_to_me(None);
                        }
                    }
                });
            }
        });
    page.reveal = false;
    act
}

/// Whether a click whose press began at `press` came too soon after a page opened at `opened`
/// to be a pick on it: within `delay` (a double-click's), it is the second click of a
/// double-click begun before the page was there; with no press seen on the page (`None`), it
/// was pressed before the page opened.
#[must_use]
pub fn too_soon(opened: f64, press: Option<f64>, delay: f64) -> bool {
    press.is_none_or(|t| t < opened + delay)
}

/// The id of case card `i` (its clicks).
#[must_use]
pub fn card_id(i: usize) -> egui::Id {
    egui::Id::unique(("case browser card", i))
}

/// The id of the shown page's point card `j` (its clicks).
#[must_use]
pub fn point_id(j: usize) -> egui::Id {
    egui::Id::unique(("case browser point", j))
}

/// Paints `slot` into `pic`: the picture, or a placeholder saying why there is none.
fn paint_slot(p: &egui::Painter, pic: egui::Rect, slot: &Slot, visuals: &egui::Visuals) {
    match slot {
        Slot::Ready(t) => {
            p.image(
                t.id(),
                pic,
                egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
                Color32::WHITE,
            );
        }
        Slot::None(why) => {
            p.rect_filled(pic, 4.0, visuals.faint_bg_color);
            let text = why.as_str();
            p.text(
                pic.center(),
                egui::Align2::CENTER_CENTER,
                text,
                egui::FontId::proportional(11.0),
                visuals.weak_text_color(),
            );
        }
    }
}

/// A card's frame: filled (lighter when hovered), framed in the accent colour for the one
/// shown, in the selection colour for the one the keys mark.
fn frame(
    p: &egui::Painter,
    r: &egui::Response,
    visuals: &egui::Visuals,
    current: bool,
    marked: bool,
) {
    let fill = if r.hovered() {
        visuals.widgets.hovered.weak_bg_fill
    } else {
        visuals.extreme_bg_color
    };
    p.rect_filled(r.rect, 6.0, fill);
    let stroke = if current {
        egui::Stroke::new(2.5, visuals.selection.stroke.color)
    } else if marked {
        egui::Stroke::new(2.0, visuals.selection.bg_fill)
    } else {
        visuals.widgets.noninteractive.bg_stroke
    };
    p.rect_stroke(r.rect, 6.0, stroke, egui::StrokeKind::Inside);
}

/// Lines of text under a card's picture, each cut to one line of `width`, from `y` down.
fn lines(
    ui: &egui::Ui,
    p: &egui::Painter,
    x: f32,
    mut y: f32,
    width: f32,
    lines: Vec<(String, egui::FontId, Color32)>,
) {
    for (text, font, colour) in lines {
        let mut job =
            egui::text::LayoutJob::single_section(text, egui::TextFormat::simple(font, colour));
        job.wrap = egui::text::TextWrapping::truncate_at_width(width);
        let galley = ui.fonts_mut(|f| f.layout_job(job));
        let h = galley.size().y;
        p.galley(egui::pos2(x, y), galley, colour);
        y += h + 1.0;
    }
}

/// The colour a standing is written in: a known failure orange, scx ahead blue, a match green
/// (the cards here and the test-point block beside the parameters, PF6326).
pub(crate) fn status_colour(status: &str, known: bool) -> Color32 {
    if known {
        Color32::from_rgb(230, 150, 60)
    } else if status == "ahead" {
        Color32::from_rgb(110, 170, 255)
    } else {
        Color32::from_rgb(110, 200, 120)
    }
}

/// One case card: the picture, the name, the description on one line (all of it on hover)
/// and the marks.
fn card_ui(
    ui: &mut egui::Ui,
    i: usize,
    card: &Card,
    slot: &Slot,
    current: bool,
    marked: bool,
) -> egui::Response {
    let (rect, _) = ui.allocate_exact_size(CARD, egui::Sense::hover());
    let r = ui.interact(rect, card_id(i), egui::Sense::click());
    let visuals = ui.visuals().clone();
    let p = ui.painter_at(rect);
    frame(&p, &r, &visuals, current, marked);
    let pic = egui::Rect::from_min_size(
        rect.min + egui::vec2(6.0, 6.0),
        egui::vec2(crate::thumb::WIDTH as f32, crate::thumb::HEIGHT as f32),
    );
    paint_slot(&p, pic, slot, &visuals);
    lines(
        ui,
        &p,
        rect.left() + 6.0,
        pic.bottom() + 4.0,
        CARD.x - 12.0,
        vec![
            (
                card.name.to_string(),
                egui::FontId::proportional(14.0),
                visuals.strong_text_color(),
            ),
            (
                card.about.clone(),
                egui::FontId::proportional(11.5),
                visuals.text_color(),
            ),
            (
                card.marks(),
                egui::FontId::proportional(11.0),
                if card.known > 0 {
                    status_colour("", true)
                } else {
                    visuals.weak_text_color()
                },
            ),
        ],
    );
    if current {
        shown_tag(&p, pic, &visuals);
    }
    r.on_hover_text(format!("{}\n{}\n{}", card.name, card.about, card.marks()))
        .on_hover_cursor(egui::CursorIcon::PointingHand)
}

/// The `shown` tag on the picture of the case (or point) on screen.
fn shown_tag(p: &egui::Painter, pic: egui::Rect, visuals: &egui::Visuals) {
    p.text(
        pic.left_top() + egui::vec2(4.0, 4.0),
        egui::Align2::LEFT_TOP,
        "shown",
        egui::FontId::proportional(11.0),
        visuals.selection.stroke.color,
    );
}

/// One test point card: the picture, the name, its standing and its values (the note and all
/// values on hover).
#[allow(clippy::too_many_arguments)]
fn point_ui(
    ui: &mut egui::Ui,
    j: usize,
    slot: &Slot,
    tp: &scx_lab::points::TestPoint,
    status: &str,
    known: bool,
    values: &str,
    current: bool,
    marked: bool,
) -> egui::Response {
    let (rect, _) = ui.allocate_exact_size(POINT_CARD, egui::Sense::hover());
    let r = ui.interact(rect, point_id(j), egui::Sense::click());
    let visuals = ui.visuals().clone();
    let p = ui.painter_at(rect);
    frame(&p, &r, &visuals, current, marked);
    let pic = egui::Rect::from_min_size(
        rect.min + egui::vec2(6.0, 6.0),
        egui::vec2(
            crate::thumb::POINT_WIDTH as f32,
            crate::thumb::POINT_HEIGHT as f32,
        ),
    );
    paint_slot(&p, pic, slot, &visuals);
    lines(
        ui,
        &p,
        rect.left() + 6.0,
        pic.bottom() + 4.0,
        POINT_CARD.x - 12.0,
        vec![
            (
                tp.name.clone(),
                egui::FontId::proportional(12.5),
                visuals.strong_text_color(),
            ),
            (
                status.to_string(),
                egui::FontId::proportional(11.5),
                status_colour(status, known),
            ),
            (
                values.to_string(),
                egui::FontId::proportional(11.0),
                visuals.weak_text_color(),
            ),
        ],
    );
    if current {
        shown_tag(&p, pic, &visuals);
    }
    r.on_hover_text(format!(
        "{}: {}\n{}\n{values}",
        tp.name,
        crate::points::status_text(tp),
        tp.note
    ))
    .on_hover_cursor(egui::CursorIcon::PointingHand)
}

/// The keyboard marks and placeholders need no window: what the browser keeps and moves is
/// tested here; the window itself in the screenshots (coord/pictures/PF6131).
#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn card(name: &str, about: &str) -> Card {
        Card {
            name: name.into(),
            mark: crate::pin::script_mark(name),
            about: about.to_string(),
            points: 0,
            known: 0,
            ahead: 0,
        }
    }

    #[test]
    fn the_filter_keeps_cards_holding_every_word_in_name_or_description() {
        let cards = vec![
            card(
                "two_cylinders",
                "Cylinder B united with cylinder A; joint rounded",
            ),
            card("sphere_box", "A box with a sphere cut from its corner"),
            card(
                "torus_box_corner",
                "A torus against a box's corner, rounded",
            ),
        ];
        assert_eq!(filter(&cards, ""), vec![0, 1, 2]);
        assert_eq!(filter(&cards, "   "), vec![0, 1, 2]);
        assert_eq!(filter(&cards, "BOX"), vec![1, 2]);
        assert_eq!(filter(&cards, "two cyl"), vec![0]);
        assert_eq!(filter(&cards, "rounded box"), vec![2]);
        assert_eq!(filter(&cards, "sphere_box"), vec![1]);
        assert!(filter(&cards, "nothing like it").is_empty());
    }

    #[test]
    fn the_keys_move_the_mark_through_the_shown_cards_and_stop_at_the_edges() {
        // seven cards shown, three to a row: 0 1 2 / 3 4 5 / 6, as card indices 10..17
        let shown: Vec<usize> = (10..17).collect();
        assert_eq!(step(&shown, None, Move::On, 3), Some(10));
        assert_eq!(step(&shown, Some(99), Move::Down, 3), Some(10));
        assert_eq!(step(&shown, Some(10), Move::Back, 3), Some(10));
        assert_eq!(step(&shown, Some(10), Move::On, 3), Some(11));
        assert_eq!(step(&shown, Some(11), Move::Down, 3), Some(14));
        assert_eq!(step(&shown, Some(14), Move::Down, 3), Some(14));
        assert_eq!(step(&shown, Some(13), Move::Down, 3), Some(16));
        assert_eq!(step(&shown, Some(16), Move::On, 3), Some(16));
        assert_eq!(step(&shown, Some(14), Move::Up, 3), Some(11));
        assert_eq!(step(&shown, Some(11), Move::Up, 3), Some(11));
        assert_eq!(step(&[], Some(3), Move::On, 3), None);
        // Enter: the marked card where shown, else the first shown, else none
        assert_eq!(chosen(&shown, Some(12)), Some(12));
        assert_eq!(chosen(&shown, Some(3)), Some(10));
        assert_eq!(chosen(&shown, None), Some(10));
        assert_eq!(chosen(&[], Some(3)), None);
    }

    #[test]
    fn a_preview_is_a_file_of_its_script_else_a_placeholder() {
        let file: Arc<[u8]> = Arc::from(&b"file"[..]);
        let files = BTreeMap::from([("aaaa".to_string(), file.clone())]);
        assert_eq!(found(&files, "aaaa"), Found::File(file));
        // another script of the same case (an edit) has another mark: never the old picture
        assert_eq!(found(&files, "bbbb"), Found::Placeholder);
    }

    #[test]
    fn a_click_too_soon_after_a_page_opens_is_not_a_pick() {
        assert!(too_soon(10.0, Some(10.1), 0.3));
        assert!(!too_soon(10.0, Some(10.3), 0.3));
        assert!(too_soon(10.0, None, 0.3));
    }

    /// The browser over the bundled cases, driven by input events as a window gives them.
    struct Driven {
        ctx: egui::Context,
        state: Picker,
        list: Vec<crate::Offered>,
        points: crate::PointsText,
        cards: Vec<Card>,
        previews: Previews,
        time: f64,
    }

    impl Driven {
        fn new() -> Self {
            let list: Vec<crate::Offered> = crate::CASES
                .iter()
                .map(|&(n, s)| (n.into(), s.into()))
                .collect();
            let points = crate::bundled_points();
            let cards = cards(&list, &points);
            Self {
                ctx: egui::Context::default(),
                state: Picker::on(None),
                list,
                points,
                cards,
                previews: Previews::default(),
                time: 0.0,
            }
        }

        /// One frame `dt` seconds on, with `events`; the browser's outcome.
        fn frame(&mut self, dt: f64, events: Vec<egui::Event>) -> Outcome {
            self.time += dt;
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1400.0, 900.0),
                )),
                time: Some(self.time),
                events,
                ..Default::default()
            };
            let mut out = Outcome::Open;
            let ctx = self.ctx.clone();
            let mut full = ctx.run_ui(input, |ui| {
                out = ui_of(ui.ctx(), self);
            });
            // no painter here: the textures made (the pictures, the font) are let go
            full.textures_delta.clear();
            out
        }

        /// A press and a release at `at`, `gap` seconds apart: the outcome of each frame.
        fn click(&mut self, at: egui::Pos2, dt: f64, gap: f64) -> [Outcome; 2] {
            let button = |pressed| egui::Event::PointerButton {
                pos: at,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            };
            let a = self.frame(dt, vec![egui::Event::PointerMoved(at), button(true)]);
            let b = self.frame(gap, vec![button(false)]);
            [a, b]
        }

        /// A press and its release in one frame at time `t` (a slow frame takes both).
        fn batched_click(&mut self, at: egui::Pos2, t: f64) -> Outcome {
            let button = |pressed| egui::Event::PointerButton {
                pos: at,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            };
            let dt = t - self.time;
            self.frame(
                dt,
                vec![egui::Event::PointerMoved(at), button(true), button(false)],
            )
        }

        fn centre_of(&self, id: egui::Id) -> egui::Pos2 {
            self.ctx.read_response(id).expect("drawn").rect.center()
        }
    }

    fn ui_of(ctx: &egui::Context, d: &mut Driven) -> Outcome {
        ui(
            ctx,
            &mut d.state,
            &d.cards,
            &d.list,
            &d.points,
            None,
            None,
            &mut d.previews,
        )
    }

    #[test]
    fn a_click_taken_in_one_frame_soon_after_the_page_opens_picks_none() {
        let mut d = Driven::new();
        for _ in 0..3 {
            d.frame(0.01, Vec::new());
        }
        let case = d.list.iter().position(|c| &*c.0 == "sphere_box").unwrap();
        let at = d.centre_of(card_id(case));
        // the case's click: press at 0.10, release at 0.15; the page opens at 0.16
        let dt = 0.10 - d.time;
        assert_eq!(d.click(at, dt, 0.05), [Outcome::Open, Outcome::Open]);
        d.frame(0.16 - d.time, Vec::new());
        let point = d.centre_of(point_id(0));
        // a click whose press and release come in one frame at 0.24: not a pick
        assert_eq!(d.batched_click(point, 0.24), Outcome::Open);
        // the same at 1.20: a pick
        assert_eq!(d.batched_click(point, 1.20), Outcome::Point(case, 0));
    }

    #[test]
    fn a_new_source_keeps_no_picture_of_the_last() {
        let ctx = egui::Context::default();
        let mut previews = Previews::default();
        let picture = crate::thumb::Picture {
            width: 1,
            height: 1,
            rgba: vec![1, 2, 3, 255],
        };
        let file: Arc<[u8]> = crate::thumb::encode(&picture).into();
        // a server with a picture of mark "zzzz", then one with none for it
        previews.source(BTreeMap::from([("zzzz".to_string(), file)]));
        assert!(matches!(previews.slot(&ctx, "zzzz"), Slot::Ready(_)));
        previews.source(BTreeMap::new());
        assert!(matches!(previews.slot(&ctx, "zzzz"), Slot::None(_)));
        // the built-in pictures stay
        assert_eq!(previews.files.len(), built_in().len());
    }

    #[test]
    fn a_double_click_on_a_case_shows_its_points_and_picks_none() {
        let mut d = Driven::new();
        for _ in 0..3 {
            d.frame(0.1, Vec::new());
        }
        let case = d.list.iter().position(|c| &*c.0 == "sphere_box").unwrap();
        let at = d.centre_of(card_id(case));
        // a double-click: the first click shows the page, under the pointer a point's card
        assert_eq!(d.click(at, 0.5, 0.05), [Outcome::Open, Outcome::Open]);
        d.frame(0.01, Vec::new());
        let under = (0..64).find(|&j| {
            d.ctx
                .read_response(point_id(j))
                .is_some_and(|r| r.rect.contains(at))
        });
        assert!(under.is_some(), "a point's card is under the pointer");
        // its second click lands on that point: not a pick
        assert_eq!(d.click(at, 0.05, 0.05), [Outcome::Open, Outcome::Open]);
        // a click there later is
        let j = under.unwrap();
        let at = d.centre_of(point_id(j));
        assert_eq!(d.click(at, 1.0, 0.05)[1], Outcome::Point(case, j));
    }

    #[test]
    fn the_built_in_pictures_are_keyed_by_what_they_were_drawn_from() {
        // a build given pictures holds them by 16 hex digit keys, of bundled cases only
        let names: BTreeSet<&str> = crate::CASES.iter().map(|(n, _)| *n).collect();
        for (name, key, _) in crate::PREVIEWS {
            assert!(names.contains(name), "{name}");
            assert_eq!(key.len(), 16);
        }
        assert_eq!(built_in().len(), crate::PREVIEWS.len());
    }

    /// A bundled test point made over: `values` under `mode`, expected to match.
    fn point(values: &[(&str, scx_lab::Value)], mode: scx_lab::Mode) -> scx_lab::points::TestPoint {
        let any = crate::bundled_points()
            .values()
            .find_map(|t| crate::points::Points::load(Some(t)).list().first().cloned())
            .expect("a bundled point");
        scx_lab::points::TestPoint {
            values: values
                .iter()
                .map(|(k, v)| ((*k).to_string(), v.clone()))
                .collect(),
            mode,
            expect: scx_lab::points::Expect::Match,
            ..any
        }
    }

    #[test]
    fn a_points_picture_key_names_its_script_mode_and_values() {
        use scx_lab::{Mode, Value};
        let a = point(
            &[
                ("r", Value::Num(1.5)),
                ("blend", Value::Text("round".into())),
            ],
            Mode::Sample,
        );
        let key = point_key("0123456789abcdef", &a);
        assert_eq!(key.len(), 16);
        assert_eq!(key, point_key("0123456789abcdef", &a.clone()));
        // another script, mode or value is another picture
        assert_ne!(key, point_key("fedcba9876543210", &a));
        let mut b = a.clone();
        b.mode = Mode::Prove;
        assert_ne!(key, point_key("0123456789abcdef", &b));
        let mut c = a.clone();
        c.values.insert("r".into(), Value::Num(1.5000001));
        assert_ne!(key, point_key("0123456789abcdef", &c));
    }

    #[test]
    fn a_point_lists_its_standing_and_its_values_apart_from_the_defaults() {
        use scx_lab::{Mode, Value};
        let p = point(
            &[("r", Value::Num(1.5)), ("lean", Value::Num(90.0))],
            Mode::Sample,
        );
        let defaults = scx_lab::Point::from([
            ("r".to_string(), Value::Num(1.5)),
            ("lean".to_string(), Value::Num(45.0)),
        ]);
        assert_eq!(values_text(&p, &defaults), "lean 90");
        let mut q = p.clone();
        q.values.insert("lean".into(), Value::Num(45.0));
        assert_eq!(values_text(&q, &defaults), "defaults");
        q.mode = Mode::Prove;
        assert_eq!(values_text(&q, &defaults), "prove");
        assert_eq!(status_word(&p), ("match".to_string(), false));
        let mut k = p.clone();
        k.expect = scx_lab::points::Expect::Ahead;
        assert_eq!(status_word(&k), ("ahead".to_string(), false));
        k.expect = scx_lab::points::Expect::Truth(scx_lab::points::Truth {
            volume: 1000.0,
            tol: 0.001,
            bug: "a-slug".to_string(),
        });
        assert_eq!(status_word(&k), ("truth".to_string(), false));
    }

    #[test]
    fn a_known_failure_names_its_row() {
        // a bundled case's known point (the published cases carry some)
        let points = crate::bundled_points();
        let known = points
            .values()
            .flat_map(|t| crate::points::Points::load(Some(t)).list().to_vec())
            .find(|p| matches!(p.expect, scx_lab::points::Expect::Known(_)))
            .expect("a known point among the bundled ones");
        let (word, is_known) = status_word(&known);
        assert!(is_known);
        assert_eq!(
            word,
            format!("known {}", known.row.clone().unwrap_or_default()).trim_end()
        );
    }

    #[test]
    fn a_published_cases_card_carries_its_description_and_point_marks() {
        let list = crate::offered();
        let points = crate::bundled_points();
        let cards = cards(&list, &points);
        assert_eq!(cards.len(), list.len());
        for (c, (name, source)) in cards.iter().zip(&list) {
            assert_eq!(c.name, *name);
            assert_eq!(c.mark, crate::pin::script_mark(source));
            assert!(!c.about.is_empty() && !c.about.contains('\n'), "{}", c.name);
            assert!(
                !c.about.starts_with("script error"),
                "{}: {}",
                c.name,
                c.about
            );
            assert!(c.known + c.ahead <= c.points);
            assert_eq!(c.points > 0, points.contains_key(&**name), "{}", c.name);
        }
        let mut c = card("x", "y");
        assert_eq!(c.marks(), "no test points");
        (c.points, c.known, c.ahead) = (12, 3, 1);
        assert_eq!(c.marks(), "12 points, 3 known, 1 ahead");
        c.points = 1;
        (c.known, c.ahead) = (0, 0);
        assert_eq!(c.marks(), "1 point");
    }

    #[test]
    fn base64_reads_what_the_server_writes() {
        assert_eq!(base64("").unwrap(), b"");
        assert_eq!(base64("Zg==").unwrap(), b"f");
        assert_eq!(base64("Zm8=").unwrap(), b"fo");
        assert_eq!(base64("Zm9v").unwrap(), b"foo");
        assert_eq!(base64("Zm9vYmFy").unwrap(), b"foobar");
        assert_eq!(base64("iVBORw0KGgo=").unwrap(), b"\x89PNG\r\n\x1a\n");
        assert!(base64("Zm9v!").is_err());
        assert!(base64("Z").is_err());
    }
}
