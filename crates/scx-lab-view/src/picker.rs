// Written for solidcorex. Apache-2.0.
//! The case browser (PF6131, Brett 12-20): a window over the view, opened from the case
//! button, holding a scrollable grid of cards, one per case: a preview picture of its default
//! body, its name, its one-line description (the script's `describe`) and small marks for its
//! test points (how many, how many known failures, how many where scx is ahead of the pin).
//! A filter box at the top keeps the cards whose name or description holds every word typed;
//! the arrow keys move between cards, Enter opens the one marked, a click opens a card, and
//! Esc or a click outside closes the window with the case unchanged.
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
//!   build) natively drawn on a background thread of its own, one case at a time, once per
//!   script for the life of the program; in the browser, where a build may only run in the
//!   worker, a placeholder.
//!
//! Every picture is held by its script's mark ([`crate::pin::script_mark`]), so a picture
//! is only ever shown for the script it was drawn from.

use std::collections::{BTreeMap, BTreeSet};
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
    /// The points scx is ahead of the pin on.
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
                scx_lab::points::Expect::Ahead => ahead += 1,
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
        let hay = format!("{} {} {}", self.name, self.name.replace('_', " "), self.about)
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
            out.push_str(&format!(", {} known", self.known));
        }
        if self.ahead > 0 {
            out.push_str(&format!(", {} ahead", self.ahead));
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
    /// None: drawn here, in the background (natively).
    Draw,
    /// None, and none can be drawn here (the browser): a placeholder.
    Placeholder,
}

/// Where the preview of the script marked `mark` comes from: a file of `files` (by mark),
/// else drawn where `can_draw`, else a placeholder.
#[must_use]
pub fn found(files: &BTreeMap<String, Arc<[u8]>>, mark: &str, can_draw: bool) -> Found {
    match files.get(mark) {
        Some(f) => Found::File(f.clone()),
        None if can_draw => Found::Draw,
        None => Found::Placeholder,
    }
}

/// The pictures built in ([`crate::PREVIEWS`]) that are of the bundled script of their
/// case, by mark.
#[must_use]
pub fn built_in() -> BTreeMap<String, Arc<[u8]>> {
    crate::PREVIEWS
        .iter()
        .filter(|(name, mark, _)| {
            crate::CASES
                .iter()
                .any(|(n, s)| n == name && crate::pin::script_mark(s) == *mark)
        })
        .map(|&(_, mark, png)| (mark.to_string(), Arc::from(png)))
        .collect()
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

/// A card's picture as the window holds it.
enum Slot {
    /// Ready to draw.
    Ready(egui::TextureHandle),
    /// Being drawn in the background.
    Drawing,
    /// None: why (shown on the placeholder).
    None(String),
}

/// The previews: the files made for scripts (built in and the server's), the pictures made
/// ready to draw, and natively the background drawer; all by script mark.
pub struct Previews {
    files: BTreeMap<String, Arc<[u8]>>,
    slots: BTreeMap<String, Slot>,
    #[cfg(not(target_arch = "wasm32"))]
    drawer: Option<Drawer>,
}

impl Default for Previews {
    fn default() -> Self {
        Self {
            files: built_in(),
            slots: BTreeMap::new(),
            #[cfg(not(target_arch = "wasm32"))]
            drawer: None,
        }
    }
}

/// The background drawer (natively): the scripts sent it are drawn one at a time, in turn,
/// on a thread of its own, each picture sent back by its mark.
#[cfg(not(target_arch = "wasm32"))]
struct Drawer {
    ask: std::sync::mpsc::Sender<(String, Arc<str>)>,
    got: std::sync::mpsc::Receiver<(String, Result<crate::thumb::Picture, String>)>,
}

#[cfg(not(target_arch = "wasm32"))]
impl Drawer {
    fn new(ctx: egui::Context) -> Self {
        let (ask, todo) = std::sync::mpsc::channel::<(String, Arc<str>)>();
        let (done, got) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            for (mark, source) in todo {
                let picture = crate::thumb::of_case(&source);
                if done.send((mark, picture)).is_err() {
                    return;
                }
                ctx.request_repaint();
            }
        });
        Self { ask, got }
    }
}

impl Previews {
    /// Adds the picture files `files` (a server's, by mark) to those held.
    pub fn add_files(&mut self, files: BTreeMap<String, Arc<[u8]>>) {
        self.files.extend(files);
    }

    /// Takes the pictures the background drawer has finished.
    fn poll(&mut self, ctx: &egui::Context) {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(d) = &self.drawer {
            while let Ok((mark, picture)) = d.got.try_recv() {
                let slot = match picture {
                    Ok(p) => Slot::Ready(texture(ctx, &mark, &p)),
                    Err(why) => Slot::None(why),
                };
                self.slots.insert(mark, slot);
            }
        }
        let _ = ctx;
    }

    /// The slot of the card `card` (script `source`), made on first asking: a file decoded,
    /// or natively the drawing asked of the background.
    fn slot(&mut self, ctx: &egui::Context, card: &Card, source: &Arc<str>) -> &Slot {
        if !self.slots.contains_key(&card.mark) {
            let slot = match found(&self.files, &card.mark, cfg!(not(target_arch = "wasm32"))) {
                Found::File(bytes) => match crate::thumb::unpng(&bytes) {
                    Ok(p) => Slot::Ready(texture(ctx, &card.mark, &p)),
                    Err(why) => Slot::None(why),
                },
                Found::Placeholder => Slot::None("no preview".to_string()),
                Found::Draw => self.draw(ctx, &card.mark, source),
            };
            self.slots.insert(card.mark.clone(), slot);
        }
        self.slots.get(&card.mark).unwrap_or(&Slot::Drawing)
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn draw(&mut self, ctx: &egui::Context, mark: &str, source: &Arc<str>) -> Slot {
        let d = self.drawer.get_or_insert_with(|| Drawer::new(ctx.clone()));
        match d.ask.send((mark.to_string(), source.clone())) {
            Ok(()) => Slot::Drawing,
            Err(_) => Slot::None("no preview (the drawer stopped)".to_string()),
        }
    }

    #[cfg(target_arch = "wasm32")]
    #[allow(clippy::unused_self)] // one signature with the native one
    fn draw(&mut self, _ctx: &egui::Context, _mark: &str, _source: &Arc<str>) -> Slot {
        Slot::None("no preview".to_string())
    }
}

fn texture(ctx: &egui::Context, mark: &str, p: &crate::thumb::Picture) -> egui::TextureHandle {
    let image = egui::ColorImage::from_rgba_unmultiplied([p.width, p.height], &p.rgba);
    ctx.load_texture(format!("preview {mark}"), image, egui::TextureOptions::LINEAR)
}

/// The browser's own state while open: the filter text, the card marked by the keys and
/// whether the view should bring it into sight.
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
}

impl Picker {
    /// The browser opened on the case `current` (marked, and brought into sight).
    #[must_use]
    pub fn on(current: Option<usize>) -> Self {
        Self {
            query: String::new(),
            at: current,
            reveal: true,
            shown: false,
        }
    }
}

/// What the browser's frame ended in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// Still open.
    Open,
    /// Closed with the case unchanged.
    Closed,
    /// The card at this index was chosen: open its case.
    Chosen(usize),
}

/// A card's size, and the gap between cards.
const CARD: egui::Vec2 = egui::vec2(
    crate::thumb::WIDTH as f32 + 12.0,
    crate::thumb::HEIGHT as f32 + 62.0,
);
const GAP: f32 = 8.0;

/// Draws the browser over the window: `cards` with the scripts `list` (in the same order),
/// the case shown `current` highlighted.
pub fn ui(
    ctx: &egui::Context,
    state: &mut Picker,
    cards: &[Card],
    list: &[crate::Offered],
    current: Option<usize>,
    previews: &mut Previews,
) -> Outcome {
    previews.poll(ctx);
    let screen = ctx.content_rect();
    // as many columns as fit in most of the window, from 1 to 5
    let columns = (((screen.width() * 0.9 - 32.0 + GAP) / (CARD.x + GAP)).floor() as usize).clamp(1, 5);
    let width = columns as f32 * (CARD.x + GAP) - GAP;
    let mut outcome = Outcome::Open;
    let shown = filter(cards, &state.query);
    // the keys, taken before the filter box sees them (it keeps the typing)
    let moves = ctx.input_mut(|i| {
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
        (m, enter)
    });
    for m in moves.0 {
        state.at = step(&shown, state.at, m, columns);
        state.reveal = true;
    }
    if moves.1
        && let Some(i) = chosen(&shown, state.at)
    {
        outcome = Outcome::Chosen(i);
    }
    let modal = egui::Modal::new(egui::Id::new("case browser")).show(ctx, |ui| {
        ui.set_width(width);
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
            RichText::new("arrows move, Enter opens, Esc closes; a click opens a case")
                .small()
                .weak(),
        );
        ui.add_space(4.0);
        egui::ScrollArea::vertical()
            .max_height((screen.height() * 0.75).max(CARD.y + 8.0))
            .auto_shrink([false, true])
            .show(ui, |ui| {
                if shown.is_empty() {
                    ui.label(RichText::new("no case matches the filter").italics());
                }
                ui.spacing_mut().item_spacing = egui::vec2(GAP, GAP);
                for row in shown.chunks(columns) {
                    ui.horizontal(|ui| {
                        for &i in row {
                            let (Some(card), Some((_, source))) = (cards.get(i), list.get(i))
                            else {
                                continue;
                            };
                            let r = card_ui(
                                ui,
                                card,
                                previews.slot(ctx, card, source),
                                current == Some(i),
                                state.at == Some(i),
                            );
                            if r.clicked() {
                                outcome = Outcome::Chosen(i);
                            }
                            if state.reveal && state.at == Some(i) {
                                r.scroll_to_me(None);
                            }
                        }
                    });
                }
            });
    });
    state.reveal = false;
    if outcome == Outcome::Open && modal.should_close() {
        outcome = Outcome::Closed;
    }
    outcome
}

/// One card: the picture, the name, the description on one line (all of it on hover) and
/// the marks; framed in the accent colour for the case shown, in the selection colour for
/// the card the keys mark.
fn card_ui(ui: &mut egui::Ui, card: &Card, slot: &Slot, current: bool, marked: bool) -> egui::Response {
    let (rect, r) = ui.allocate_exact_size(CARD, egui::Sense::click());
    let visuals = ui.visuals().clone();
    let p = ui.painter_at(rect);
    let fill = if r.hovered() {
        visuals.widgets.hovered.weak_bg_fill
    } else {
        visuals.extreme_bg_color
    };
    p.rect_filled(rect, 6.0, fill);
    let stroke = if current {
        egui::Stroke::new(2.5, visuals.selection.stroke.color)
    } else if marked {
        egui::Stroke::new(2.0, visuals.selection.bg_fill)
    } else {
        visuals.widgets.noninteractive.bg_stroke
    };
    p.rect_stroke(rect, 6.0, stroke, egui::StrokeKind::Inside);
    let pic = egui::Rect::from_min_size(
        rect.min + egui::vec2(6.0, 6.0),
        egui::vec2(crate::thumb::WIDTH as f32, crate::thumb::HEIGHT as f32),
    );
    match slot {
        Slot::Ready(t) => {
            p.image(
                t.id(),
                pic,
                egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)),
                Color32::WHITE,
            );
        }
        Slot::Drawing | Slot::None(_) => {
            p.rect_filled(pic, 4.0, visuals.faint_bg_color);
            let text = match slot {
                Slot::None(why) => why.as_str(),
                _ => "drawing the preview...",
            };
            p.text(
                pic.center(),
                egui::Align2::CENTER_CENTER,
                text,
                egui::FontId::proportional(11.0),
                visuals.weak_text_color(),
            );
        }
    }
    let text_w = CARD.x - 12.0;
    let mut y = pic.bottom() + 4.0;
    for (text, font, colour) in [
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
                Color32::from_rgb(230, 150, 60)
            } else {
                visuals.weak_text_color()
            },
        ),
    ] {
        let mut job = egui::text::LayoutJob::single_section(
            text,
            egui::TextFormat::simple(font, colour),
        );
        job.wrap = egui::text::TextWrapping::truncate_at_width(text_w);
        let galley = ui.fonts_mut(|f| f.layout_job(job));
        let h = galley.size().y;
        p.galley(egui::pos2(rect.left() + 6.0, y), galley, colour);
        y += h + 1.0;
    }
    if current {
        p.text(
            pic.left_top() + egui::vec2(4.0, 4.0),
            egui::Align2::LEFT_TOP,
            "shown",
            egui::FontId::proportional(11.0),
            visuals.selection.stroke.color,
        );
    }
    r.on_hover_text(format!("{}\n{}\n{}", card.name, card.about, card.marks()))
        .on_hover_cursor(egui::CursorIcon::PointingHand)
}

/// The keyboard marks and placeholders need no window: what the browser keeps and moves is
/// tested here; the window itself in the screenshots (coord/pictures/PF6131).
#[cfg(test)]
mod tests {
    use super::*;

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
            card("two_cylinders", "Cylinder B united with cylinder A; joint rounded"),
            card("sphere_box", "A box with a sphere cut from its corner"),
            card("torus_box_corner", "A torus against a box's corner, rounded"),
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
    fn a_preview_is_a_file_of_its_script_else_drawn_natively_else_a_placeholder() {
        let png: Arc<[u8]> = Arc::from(&b"png"[..]);
        let files = BTreeMap::from([("aaaa".to_string(), png.clone())]);
        assert_eq!(found(&files, "aaaa", true), Found::File(png.clone()));
        assert_eq!(found(&files, "aaaa", false), Found::File(png));
        // another script of the same case (an edit) has another mark: never the old picture
        assert_eq!(found(&files, "bbbb", true), Found::Draw);
        assert_eq!(found(&files, "bbbb", false), Found::Placeholder);
    }

    #[test]
    fn the_built_in_pictures_are_only_those_of_the_bundled_scripts() {
        // every picture built in is keyed by the mark of its case's bundled script
        let marks: BTreeSet<String> = crate::CASES
            .iter()
            .map(|(_, s)| crate::pin::script_mark(s))
            .collect();
        assert!(built_in().keys().all(|m| marks.contains(m)));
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
            assert!(!c.about.starts_with("script error"), "{}: {}", c.name, c.about);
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
