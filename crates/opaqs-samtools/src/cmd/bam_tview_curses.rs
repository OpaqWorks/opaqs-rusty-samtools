//! The interactive screen of `samtools tview` (bam_tview_curses.c), without curses.
//!
//! Three parts, so that all but the last can be tested without a terminal:
//! * [`Session`]: what a key does (`curses_loop`, `tv_win_goto`, `tv_win_help`) and what is on
//!   the screen after it, a [`Grid`];
//! * [`ansi`]: a grid as terminal output, with the colours of `curses_init_colors`;
//! * [`Console`]: the terminal itself (`crossterm`), put back when it is dropped, and by a
//!   panic hook before that (the shipped EXE ends on a panic without dropping anything).
//!
//! Differences from the C screen, besides ncurses' own: messages of the library do not fall
//! into the picture, they are printed when the screen is closed; the windows move up on a
//! terminal that is too low for them; the reference list shows lengths above 2^31-1 as they
//! are; after an error the terminal is put back (C leaves it in curses mode).
use super::bam_tview::{Cell, ColorFor, Fail, Grid, TView, UNDERLINE, parse_region};
use crossterm::event::{Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use crossterm::{cursor, terminal};
use opaqs_hts::header::SamHdr;
use opaqs_hts::log::Log;
use opaqs_hts::record::strtol;
use std::io::Write;
use std::sync::Once;
use std::sync::atomic::{AtomicBool, Ordering};

/// `TV_MAX_GOTO`: the longest text of the goto window.
const TV_MAX_GOTO: usize = 48;
/// `TV_MAX_LISTREF`: the references its list shows at once.
const TV_MAX_LISTREF: usize = 6;

/// A key as the C code sees it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Key {
    /// A printable ASCII character, or the space.
    Char(u8),
    /// ctrl and this lower-case letter.
    Ctrl(u8),
    Enter,
    Esc,
    Backspace,
    Tab,
    BackTab,
    Up,
    Down,
    Left,
    Right,
    ShiftLeft,
    ShiftRight,
    /// The terminal has another size now (`KEY_RESIZE`).
    Resize,
    /// Anything else: in a window it is a key too.
    Other,
}

/// What the loop does after a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Step {
    /// The picture is as it was.
    Same,
    Show,
    /// The end, with this exit status.
    Quit(i32),
}

/// The goto window (`tv_win_goto`) with its list of references (`tv_win_listref`).
#[derive(Debug, Default)]
struct Goto {
    text: Vec<u8>,
    matches: Vec<usize>,
    tab_index: usize,
    upper_bound: usize,
    is_tabbing: bool,
    invalid: bool,
}

/// `tv_win_goto_get_completions`: the references that begin with the text, or, once it holds
/// a colon, the one reference named before it.
fn completions(h: &SamHdr, text: &[u8]) -> Vec<usize> {
    let colon = text.iter().position(|&c| c == b':');
    let name = &text[..colon.unwrap_or(text.len())];
    let mut all = 0..h.n_targets();
    if colon.is_some() {
        all.find(|&i| h.target_name(i) == name)
            .into_iter()
            .collect()
    } else {
        all.filter(|&i| h.target_name(i).starts_with(name))
            .collect()
    }
}

/// What a key did to the goto window.
enum GotoStep {
    Stay,
    Leave,
    To(Option<i32>, i64),
}

impl Goto {
    fn new(h: &SamHdr, tid: i32, left_pos: i64) -> Self {
        let mut text = Vec::new();
        if let Some(i) = usize::try_from(tid).ok().filter(|&i| i < h.n_targets()) {
            text.extend_from_slice(h.target_name(i));
            text.extend_from_slice(format!(":{}", left_pos + 1).as_bytes());
            text.truncate(TV_MAX_GOTO);
        }
        Self {
            matches: completions(h, &text),
            text,
            upper_bound: TV_MAX_LISTREF,
            ..Self::default()
        }
    }

    /// Tab, the arrows and shift-tab: from one reference of the list to the next.
    fn tab(&mut self, h: &SamHdr, back: bool) {
        let n = self.matches.len();
        if self.is_tabbing {
            if back && self.tab_index == 0 {
                self.tab_index = n.saturating_sub(1);
                self.upper_bound = if n == 0 { TV_MAX_LISTREF } else { n - 1 };
            } else if back {
                self.tab_index -= 1;
            } else {
                self.tab_index += 1;
            }
            if self.tab_index >= n {
                self.tab_index = 0;
                self.upper_bound = TV_MAX_LISTREF;
            }
            if n > 0 {
                if self.tab_index >= self.upper_bound {
                    self.upper_bound += 1;
                }
                if self.tab_index + TV_MAX_LISTREF < self.upper_bound {
                    self.upper_bound -= 1;
                }
            }
        } else {
            self.is_tabbing = true;
        }
        if let Some(&i) = self.matches.get(self.tab_index) {
            self.text = h.target_name(i).to_vec();
            self.text.push(b':');
            self.text.truncate(TV_MAX_GOTO);
        }
    }

    fn key(&mut self, h: &mut SamHdr, key: Key, log: &mut Log<'_>) -> GotoStep {
        self.invalid = false;
        match key {
            Key::Backspace | Key::Ctrl(b'h') => {
                self.text.pop();
            }
            Key::Enter => {
                if self.text.first() == Some(&b'=') {
                    let beg = strtol(&self.text[1..], 10).0.saturating_sub(1);
                    if beg > 0 {
                        return GotoStep::To(None, beg);
                    }
                } else if let Some((tid, beg)) = parse_region(h, &self.text, log) {
                    return GotoStep::To(Some(tid), beg);
                }
                self.invalid = true;
            }
            Key::Tab | Key::Down | Key::Up | Key::BackTab => {
                self.tab(h, matches!(key, Key::Up | Key::BackTab));
                return GotoStep::Stay;
            }
            Key::Char(c) if c.is_ascii_graphic() => {
                if self.text.len() < TV_MAX_GOTO {
                    self.text.push(c);
                }
            }
            Key::Ctrl(b'w') => self.text.clear(),
            Key::Esc => return GotoStep::Leave,
            _ => {}
        }
        self.tab_index = 0;
        self.upper_bound = TV_MAX_LISTREF;
        self.matches = completions(h, &self.text);
        GotoStep::Stay
    }

    /// Both windows onto `g`; where the cursor stands.
    fn draw(&self, h: &SamHdr, g: &mut Grid, mrow: usize) -> (usize, usize) {
        let up = mrow.min(13);
        let w = Window::new(g, up.saturating_sub(3), 5, 3, TV_MAX_GOTO + 10);
        w.put(g, 1, 2, b"Goto: ");
        if self.invalid {
            w.put(g, 1, TV_MAX_GOTO - 1, b"[Invalid]");
        }
        w.put(g, 1, 8, &self.text);
        // the list is drawn last: its lower border is the upper one of the other window
        let l = Window::new(g, up.saturating_sub(10), 5, 8, TV_MAX_GOTO + 10);
        if self.matches.is_empty() {
            l.put(g, 3, 18, b"No references found.");
        }
        let offset = self.upper_bound.saturating_sub(TV_MAX_LISTREF);
        for (i, &m) in self
            .matches
            .iter()
            .skip(offset)
            .take(TV_MAX_LISTREF)
            .enumerate()
        {
            if self.tab_index == i + offset {
                l.put(g, i + 1, 1, b">");
            }
            let mut s = h.target_name(m).to_vec();
            s.extend_from_slice(format!("  length: {}", h.tid2len(m as i32)).as_bytes());
            s.truncate(TV_MAX_GOTO - 1);
            l.put(g, i + 1, 2, &s);
        }
        if self.upper_bound < self.matches.len() {
            l.put(g, TV_MAX_LISTREF - 1, TV_MAX_GOTO + 8, b"|");
            l.put(g, TV_MAX_LISTREF, TV_MAX_GOTO + 8, b"v");
        }
        if offset > 0 {
            l.put(g, 1, TV_MAX_GOTO + 8, b"^");
            l.put(g, 2, TV_MAX_GOTO + 8, b"|");
        }
        (w.y + 1, w.x + 8 + self.text.len())
    }
}

/// A bordered, empty window at (`y`, `x`) of the grid.
struct Window {
    y: usize,
    x: usize,
}

impl Window {
    /// `newwin`, `wclear`, `wborder(win, '|', '|', '-', '-', '+', '+', '+', '+')`.
    fn new(g: &mut Grid, y: usize, x: usize, rows: usize, cols: usize) -> Self {
        for r in 0..rows {
            let edge = r == 0 || r == rows - 1;
            for c in 0..cols {
                let ch = match (edge, c == 0 || c == cols - 1) {
                    (true, true) => b'+',
                    (true, false) => b'-',
                    (false, true) => b'|',
                    (false, false) => b' ',
                };
                g.put(y + r, x + c, ch, 0);
            }
        }
        Self { y, x }
    }

    /// `mvwprintw`.
    fn put(&self, g: &mut Grid, y: usize, x: usize, s: &[u8]) {
        g.text(self.y + y, self.x + x, s);
    }
}

/// The lines of the help window (`tv_win_help`).
const HELP: [&str; 28] = [
    "        -=-    Help    -=- ",
    "",
    "?          This window",
    "Arrows     Small scroll movement",
    "h,j,k,l    Small scroll movement",
    "H,J,K,L    Large scroll movement",
    "ctrl-H     Scroll 1k left",
    "ctrl-L     Scroll 1k right",
    "space      Scroll one screen",
    "backspace  Scroll back one screen",
    "g          Go to specific location",
    "m          Color for mapping qual",
    "n          Color for nucleotide",
    "b          Color for base quality",
    "c          Color for cs color",
    "z          Color for cs qual",
    ".          Toggle on/off dot view",
    "s          Toggle on/off ref skip",
    "r          Toggle on/off rd name",
    "N          Turn on nt view",
    "C          Turn on cs view",
    "i          Toggle on/off ins",
    "v          Inverse video",
    "q          Exit",
    "",
    "Underline:      Secondary or orphan",
    "Blue:    0-9    Green: 10-19",
    "Yellow: 20-29   White: >=30",
];

fn draw_help(g: &mut Grid, mrow: usize) {
    let w = Window::new(g, mrow.saturating_sub(30).min(5), 5, 30, 40);
    for (i, l) in HELP.iter().enumerate() {
        w.put(g, i + 1, 2, l.as_bytes());
    }
}

/// What is open above the alignment.
#[derive(Debug, Default)]
enum Open {
    #[default]
    Nothing,
    Help,
    Goto(Goto),
}

/// `curses_loop`: the place on the genome and the open window.
#[derive(Debug, Default)]
pub struct Session {
    tid: i32,
    pos: i64,
    open: Open,
}

impl Session {
    /// The first picture (`tv->my_drawaln` of `bam_tview_main`).
    pub fn start(tv: &mut TView<'_>, size: (i32, i32), log: &mut Log<'_>) -> Result<Self, Fail> {
        (tv.view.mcol, tv.view.mrow) = size;
        let s = Self {
            tid: tv.curr_tid,
            pos: tv.left_pos(),
            open: Open::Nothing,
        };
        tv.draw(s.tid, s.pos, log)?;
        Ok(s)
    }

    /// The end of the loop's body: the alignment at the place the key led to.
    fn redraw(&mut self, tv: &mut TView<'_>, log: &mut Log<'_>) -> Result<Step, Fail> {
        self.pos = self.pos.max(0);
        tv.view.row_shift = tv.view.row_shift.max(0);
        tv.draw(self.tid, self.pos, log)?;
        Ok(Step::Show)
    }

    /// One key. `size` is asked for the new size after [`Key::Resize`].
    pub fn key(
        &mut self,
        tv: &mut TView<'_>,
        key: Key,
        size: &mut dyn FnMut() -> (i32, i32),
        log: &mut Log<'_>,
    ) -> Result<Step, Fail> {
        if key == Key::Ctrl(b'c') {
            // ncurses' handler of SIGINT: the terminal is put back, exit status 1
            return Ok(Step::Quit(1));
        }
        if key == Key::Resize {
            (tv.view.mcol, tv.view.mrow) = size();
            return self.redraw(tv, log);
        }
        match &mut self.open {
            Open::Nothing => {}
            Open::Help => {
                self.open = Open::Nothing;
                return self.redraw(tv, log);
            }
            Open::Goto(g) => {
                match g.key(&mut tv.header, key, log) {
                    GotoStep::Stay => return Ok(Step::Show),
                    GotoStep::Leave => {}
                    GotoStep::To(tid, pos) => {
                        self.tid = tid.unwrap_or(self.tid);
                        self.pos = pos;
                    }
                }
                self.open = Open::Nothing;
                return self.redraw(tv, log);
            }
        }
        let v = &mut tv.view;
        let mcol = i64::from(v.mcol);
        let mut go = |by: i64| self.pos = self.pos.saturating_add(by);
        match key {
            Key::Char(b'?') => {
                self.open = Open::Help;
                return Ok(Step::Show);
            }
            Key::Esc | Key::Char(b'q') => return Ok(Step::Quit(0)),
            Key::Char(b'/' | b'g') => {
                self.open = Open::Goto(Goto::new(&tv.header, self.tid, tv.left_pos()));
                return Ok(Step::Show);
            }
            Key::Char(b'm') => v.color_for = ColorFor::MapQ,
            Key::Char(b'b') => v.color_for = ColorFor::BaseQ,
            Key::Char(b'n') => v.color_for = ColorFor::Nucl,
            Key::Char(b'c') => v.color_for = ColorFor::Col,
            Key::Char(b'z') => v.color_for = ColorFor::ColQ,
            Key::Char(b'v') => v.inverse = !v.inverse,
            Key::Char(b's') => v.no_skip = !v.no_skip,
            Key::Char(b'r') => v.show_name = !v.show_name,
            Key::Left | Key::Char(b'h') => go(-1),
            Key::Right | Key::Char(b'l') => go(1),
            Key::ShiftLeft | Key::Char(b'H') => go(-20),
            Key::ShiftRight | Key::Char(b'L') => go(20),
            Key::Char(b'.') => v.is_dot = !v.is_dot,
            Key::Char(b'N') => v.color_space = false,
            Key::Char(b'C') => v.color_space = true,
            Key::Char(b'i') => v.ins = !v.ins,
            Key::Ctrl(b'h') => go(-1000),
            Key::Ctrl(b'l') => go(1000),
            Key::Char(b' ') => go(mcol),
            Key::Backspace => go(-mcol),
            Key::Up | Key::Char(b'j') => v.row_shift -= 1,
            Key::Char(b'J') => v.row_shift -= 20,
            Key::Down | Key::Char(b'k') => v.row_shift = v.row_shift.saturating_add(1),
            Key::Char(b'K') => v.row_shift = v.row_shift.saturating_add(20),
            _ => return Ok(Step::Same),
        }
        self.redraw(tv, log)
    }

    /// The whole screen, and where the cursor stands when it is shown.
    pub fn picture(&self, tv: &TView<'_>) -> (Grid, Option<(usize, usize)>) {
        let mut g = tv.grid().clone();
        let mrow = usize::try_from(tv.view.mrow).unwrap_or(0);
        let cursor = match &self.open {
            Open::Nothing => None,
            Open::Help => {
                draw_help(&mut g, mrow);
                None
            }
            Open::Goto(w) => Some(w.draw(&tv.header, &mut g, mrow)),
        };
        (g, cursor)
    }
}

/// The SGR parameters of a cell: `curses_init_colors(inverse)`, pair 0 being white on black
/// (`start_color`).
fn sgr(attr: u16, inverse: bool) -> (u8, u8) {
    const BLACK: u8 = 0;
    const RED: u8 = 1;
    const GREEN: u8 = 2;
    const YELLOW: u8 = 3;
    const BLUE: u8 = 4;
    const MAGENTA: u8 = 5;
    const CYAN: u8 = 6;
    const WHITE: u8 = 7;
    // foreground and background of the inverse pairs 1 to 9
    const INVERSE: [(u8, u8); 9] = [
        (WHITE, BLUE),
        (BLACK, GREEN),
        (BLACK, YELLOW),
        (BLACK, WHITE),
        (BLACK, GREEN),
        (BLACK, CYAN),
        (WHITE, MAGENTA),
        (WHITE, RED),
        (WHITE, BLUE),
    ];
    let pair = (attr & !UNDERLINE).trailing_zeros() as usize;
    match INVERSE.get(pair.wrapping_sub(1)) {
        None => (WHITE, BLACK),
        Some(&p) if inverse => p,
        // the plain pairs are the background colours of the inverse ones, on black
        Some(&(_, bg)) => (bg, BLACK),
    }
}

/// The grid as output for a terminal of `rows` rows: every cell is written, so nothing of
/// the last picture stays; characters a terminal would act on are not sent.
pub fn ansi(g: &Grid, rows: usize, inverse: bool, cursor: Option<(usize, usize)>) -> Vec<u8> {
    let mut out = b"\x1b[?25l".to_vec();
    for y in 0..rows {
        out.extend_from_slice(format!("\x1b[{};1H", y + 1).as_bytes());
        let row: Vec<Cell> = (0..g.cols()).map(|x| g.at(y, x)).collect();
        for run in row.chunk_by(|a, b| a.attr == b.attr) {
            let (fg, bg) = sgr(run[0].attr, inverse);
            let u = if run[0].attr & UNDERLINE != 0 {
                "4;"
            } else {
                ""
            };
            out.extend_from_slice(format!("\x1b[0;{u}3{fg};4{bg}m").as_bytes());
            out.extend(run.iter().map(|c| match c.ch {
                b' '..=b'~' => c.ch,
                _ => b'?',
            }));
        }
    }
    out.extend_from_slice(b"\x1b[0m");
    if let Some((y, x)) = cursor {
        out.extend_from_slice(format!("\x1b[{};{}H\x1b[?25h", y + 1, x + 1).as_bytes());
    }
    out
}

/// What the loop needs of a terminal.
pub trait Term {
    /// Columns and rows.
    fn size(&mut self) -> std::io::Result<(i32, i32)>;
    fn show(&mut self, picture: &[u8]) -> std::io::Result<()>;
    fn key(&mut self) -> std::io::Result<Key>;
}

fn term_failed(e: &std::io::Error) -> Fail {
    Fail::tview(format!("the terminal failed: {e}").as_bytes())
}

/// `curses_loop` on `term`, from the first picture to the exit status.
pub fn run(tv: &mut TView<'_>, term: &mut dyn Term, log: &mut Log<'_>) -> Result<i32, Fail> {
    let size = term.size().map_err(|e| term_failed(&e))?;
    let mut s = Session::start(tv, size, log)?;
    let mut step = Step::Show;
    loop {
        match step {
            Step::Same => {}
            Step::Quit(status) => return Ok(status),
            Step::Show => {
                let (g, cursor) = s.picture(tv);
                let rows = usize::try_from(tv.view.mrow).unwrap_or(0);
                term.show(&ansi(&g, rows, tv.view.inverse, cursor))
                    .map_err(|e| term_failed(&e))?;
            }
        }
        let key = term.key().map_err(|e| term_failed(&e))?;
        let old = (tv.view.mcol, tv.view.mrow);
        step = s.key(tv, key, &mut || term.size().unwrap_or(old), log)?;
    }
}

/// The key of a terminal event, `None` for what is no key press.
fn key_of(e: &Event) -> Option<Key> {
    let Event::Key(KeyEvent {
        code,
        modifiers,
        kind,
        ..
    }) = e
    else {
        return matches!(e, Event::Resize(..)).then_some(Key::Resize);
    };
    if *kind == KeyEventKind::Release {
        return None;
    }
    let shift = modifiers.contains(KeyModifiers::SHIFT);
    // AltGr arrives as ctrl and alt together: a character then, not a control key
    let ctrl = modifiers.contains(KeyModifiers::CONTROL) && !modifiers.contains(KeyModifiers::ALT);
    Some(match code {
        KeyCode::Char(c) if ctrl => match c.to_ascii_lowercase() {
            'i' => Key::Tab,
            'j' | 'm' => Key::Enter,
            '[' => Key::Esc,
            c @ 'a'..='z' => Key::Ctrl(c as u8),
            _ => Key::Other,
        },
        KeyCode::Char(c @ ' '..='~') => Key::Char(*c as u8),
        KeyCode::Enter => Key::Enter,
        KeyCode::Esc => Key::Esc,
        KeyCode::Backspace => Key::Backspace,
        KeyCode::BackTab => Key::BackTab,
        KeyCode::Tab => Key::Tab,
        KeyCode::Up => Key::Up,
        KeyCode::Down => Key::Down,
        KeyCode::Left if shift => Key::ShiftLeft,
        KeyCode::Right if shift => Key::ShiftRight,
        KeyCode::Left => Key::Left,
        KeyCode::Right => Key::Right,
        _ => Key::Other,
    })
}

/// Whether escape sequences work on this terminal; on Windows this turns them on.
pub fn ansi_works() -> bool {
    #[cfg(windows)]
    {
        crossterm::ansi_support::supports_ansi()
    }
    #[cfg(not(windows))]
    {
        true
    }
}

/// Whether standard input and output are a real Windows console. The terminal window of
/// MSYS2 and Git Bash (mintty) looks like a terminal but hands over pipes: no key would ever
/// arrive.
fn is_console() -> bool {
    #[cfg(windows)]
    {
        use winapi_util::{HandleRef, console::mode};
        mode(HandleRef::stdin()).is_ok() && mode(HandleRef::stdout()).is_ok()
    }
    #[cfg(not(windows))]
    {
        true
    }
}

/// The interactive screen needs a terminal on both sides: says so and ends where C hangs,
/// or lets ncurses end the program.
pub fn check_terminal(stdin_is_tty: bool, stdout_is_tty: bool) -> Result<(), Fail> {
    if !(stdin_is_tty && stdout_is_tty) {
        return Err(Fail::tview(
            b"the interactive view needs a terminal; use -d T for text or -d H for HTML",
        ));
    }
    if !is_console() || !ansi_works() {
        return Err(Fail::tview(
            b"the interactive view does not work in this terminal window; start it from the \
              Windows Command Prompt or PowerShell (or through winpty), or use -d T for text",
        ));
    }
    Ok(())
}

/// Whether the terminal is in the state [`Console::open`] puts it in.
static OPEN: AtomicBool = AtomicBool::new(false);
static HOOK: Once = Once::new();

/// Leaves the alternate screen and raw mode, once.
fn put_back(out: &mut dyn Write) {
    if OPEN.swap(false, Ordering::SeqCst) {
        let mut s = b"\x1b[0m".to_vec();
        let _ = crossterm::queue!(
            s,
            terminal::EnableLineWrap,
            terminal::LeaveAlternateScreen,
            cursor::Show
        );
        let _ = out.write_all(&s);
        let _ = out.flush();
        let _ = terminal::disable_raw_mode();
    }
}

/// The terminal in raw mode, on its alternate screen (`initscr`, `cbreak`, `noecho`,
/// `keypad`); `endwin` is its `Drop`.
struct Console<'a> {
    out: &'a mut dyn Write,
}

impl<'a> Console<'a> {
    fn open(out: &'a mut dyn Write) -> std::io::Result<Self> {
        HOOK.call_once(|| {
            let before = std::panic::take_hook();
            std::panic::set_hook(Box::new(move |info| {
                put_back(&mut std::io::stdout());
                before(info);
            }));
        });
        terminal::enable_raw_mode()?;
        OPEN.store(true, Ordering::SeqCst);
        // from here on dropping it puts everything back, also when the next lines fail
        let c = Self { out };
        let mut s = Vec::new();
        crossterm::queue!(
            s,
            terminal::EnterAlternateScreen,
            terminal::DisableLineWrap,
            cursor::Hide
        )?;
        c.out.write_all(&s)?;
        c.out.flush()?;
        Ok(c)
    }
}

impl Drop for Console<'_> {
    fn drop(&mut self) {
        put_back(self.out);
    }
}

impl Term for Console<'_> {
    fn size(&mut self) -> std::io::Result<(i32, i32)> {
        let (cols, rows) = terminal::size()?;
        Ok((i32::from(cols), i32::from(rows)))
    }

    fn show(&mut self, picture: &[u8]) -> std::io::Result<()> {
        self.out.write_all(picture)?;
        self.out.flush()
    }

    fn key(&mut self) -> std::io::Result<Key> {
        loop {
            if let Some(k) = key_of(&crossterm::event::read()?) {
                return Ok(k);
            }
        }
    }
}

/// Library messages kept back while the screen is open; a view of damaged records could say
/// the same thing for ever, so it stops at 64 KiB.
struct Kept(Vec<u8>);

impl Write for Kept {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.0.len() < 1 << 16 {
            self.0.extend_from_slice(b);
        }
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// `curses_tv_init` to `curses_destroy`: the exit status.
pub fn interactive(
    tv: &mut TView<'_>,
    out: &mut dyn Write,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let mut kept = Kept(Vec::new());
    let r = {
        let mut klog = Log::new(&mut kept);
        klog.verbose = log.verbose;
        match Console::open(out) {
            Ok(mut c) => run(tv, &mut c, &mut klog),
            Err(e) => Err(term_failed(&e)),
        }
    };
    let _ = log.err().write_all(&kept.0);
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::StdinSource;
    use crate::cmd::bam_tview::View;
    use crate::sam_opts::GlobalArgs;
    use crate::testutil::run as samtools;
    use std::fmt::Write as _;

    /// A coordinate-sorted BAM with its index: 12 references, reads on `chr2`.
    fn bam(dir: &std::path::Path) -> String {
        let mut s = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for i in 1..=10 {
            let _ = writeln!(s, "@SQ\tSN:chr{i}\tLN:{}", i * 1000);
        }
        s.push_str("@SQ\tSN:big\tLN:4000000000\n@SQ\tSN:x:y\tLN:500\n");
        let cs = "CS:Z:T3131313131201001121313131\tCQ:Z:I5I5I5I5I5I5I5I5I5I5I5I5I";
        for (n, f, pos, q, cigar, rest) in [
            ("readA", 99, 5, 60, "10M2I5M3N8M", cs),
            ("readB", 147, 9, 15, "25M", cs),
            ("readC", 65, 9, 25, "25M", ""),
            ("readD", 256, 45, 3, "25M", ""),
        ] {
            let _ = writeln!(
                s,
                "{n}\t{f}\tchr2\t{pos}\t{q}\t{cigar}\t*\t0\t0\tACGTACGTACGGTTTACACGTACGT\t\
                 IIIII55555!!!!!IIIII55555{}{rest}",
                if rest.is_empty() { "" } else { "\t" }
            );
        }
        let sam = dir.join("k.sam");
        std::fs::write(&sam, s).expect("sam");
        let out = dir.join("k.bam").to_string_lossy().into_owned();
        let r = samtools(&["view", "-b", "-o", &out, &sam.to_string_lossy()]);
        assert_eq!(r.0, 0, "{}", String::from_utf8_lossy(&r.2));
        assert_eq!(samtools(&["index", &out]).0, 0);
        out
    }

    fn open(name: &str) -> TView<'static> {
        let mut e = Vec::new();
        let mut tv = TView::open(
            name,
            None,
            None,
            None,
            &GlobalArgs::default(),
            StdinSource::Closed,
            &mut Log::new(&mut e),
        )
        .expect("open");
        tv.go_to_start(Some("chr2:1"), &mut Log::new(&mut e))
            .expect("region");
        tv
    }

    /// The rows of a grid as `-d T` prints them.
    fn lines(g: &Grid, rows: usize) -> Vec<String> {
        (0..rows)
            .map(|y| (0..g.cols()).map(|x| g.at(y, x).ch as char).collect())
            .collect()
    }

    /// A terminal of keys: it gives them one by one and keeps every picture.
    struct Keys {
        to_press: Vec<Key>,
        size: (i32, i32),
        pictures: Vec<Vec<u8>>,
    }

    impl Term for Keys {
        fn size(&mut self) -> std::io::Result<(i32, i32)> {
            Ok(self.size)
        }
        fn show(&mut self, picture: &[u8]) -> std::io::Result<()> {
            self.pictures.push(picture.to_vec());
            Ok(())
        }
        fn key(&mut self) -> std::io::Result<Key> {
            if self.to_press.is_empty() {
                return Err(std::io::Error::other("no more keys"));
            }
            Ok(self.to_press.remove(0))
        }
    }

    /// The session after these keys on a screen of 60 by 34.
    fn after(tv: &mut TView<'_>, keys: &[Key]) -> (Session, Vec<Step>) {
        let mut e = Vec::new();
        let log = &mut Log::new(&mut e);
        let mut s = Session::start(tv, (60, 34), log).expect("start");
        let steps = keys
            .iter()
            .map(|&k| s.key(tv, k, &mut || (50, 9), log).expect("key"))
            .collect();
        (s, steps)
    }

    fn typed(s: &str) -> Vec<Key> {
        s.bytes().map(Key::Char).collect()
    }

    #[test]
    fn the_screen_is_the_text_display_cut_to_its_rows() {
        let dir = tempfile::tempdir().expect("tmp");
        let name = bam(dir.path());
        let mut tv = open(&name);
        for (keys, args) in [
            (vec![], vec!["-p", "chr2:1"]),
            (typed("llll"), vec!["-p", "chr2:5"]),
            (typed("i"), vec!["-i", "-p", "chr2:1"]),
            (vec![Key::Char(b' ')], vec!["-p", "chr2:61"]),
        ] {
            let (s, _) = after(&mut tv, &keys);
            let mut a = vec!["tview", "-d", "T", "-w", "60"];
            a.extend(args);
            a.push(&name);
            let r = samtools(&a);
            assert_eq!(r.0, 0, "{a:?}");
            let want: Vec<String> = String::from_utf8(r.1)
                .expect("ascii")
                .lines()
                .map(ToString::to_string)
                .collect();
            let (g, cursor) = s.picture(&tv);
            assert_eq!(cursor, None);
            assert_eq!(lines(&g, want.len()), want, "{keys:?}");
            tv = open(&name);
        }
        // a smaller screen: its columns, and no more rows than it has
        tv.view.row_shift = 0;
        let (s, steps) = after(&mut tv, &[Key::Resize]);
        assert_eq!(steps, [Step::Show]);
        let (g, _) = s.picture(&tv);
        assert_eq!((tv.view.mcol, tv.view.mrow, g.cols()), (50, 9, 50));
        let mut e = Vec::new();
        tv.view.mrow = 4;
        tv.draw(1, 0, &mut Log::new(&mut e)).expect("draw");
        assert_eq!(tv.grid().rows().len(), 4);
    }

    #[test]
    fn keys_move_the_view_and_switch_it() {
        let dir = tempfile::tempdir().expect("tmp");
        let mut tv = open(&bam(dir.path()));
        for (keys, pos, shift) in [
            (vec![Key::Right, Key::Char(b'l')], 2, 0),
            (vec![Key::Char(b'L'), Key::Left, Key::Char(b'h')], 18, 0),
            (
                vec![Key::ShiftRight, Key::Char(b'L'), Key::ShiftLeft],
                20,
                0,
            ),
            (vec![Key::Char(b'H')], 0, 0),
            (
                vec![Key::Ctrl(b'l'), Key::Ctrl(b'l'), Key::Ctrl(b'h')],
                1000,
                0,
            ),
            (
                vec![Key::Char(b' '), Key::Char(b' '), Key::Backspace],
                60,
                0,
            ),
            (vec![Key::Down, Key::Char(b'k'), Key::Char(b'j')], 0, 1),
            (vec![Key::Char(b'K'), Key::Up], 0, 19),
            (vec![Key::Char(b'J')], 0, 0),
        ] {
            tv.view.row_shift = 0;
            after(&mut tv, &keys);
            assert_eq!((tv.left_pos(), tv.view.row_shift), (pos, shift), "{keys:?}");
            let mut e = Vec::new();
            tv.go_to_start(Some("chr2:1"), &mut Log::new(&mut e))
                .expect("start");
        }
        let (_, steps) = after(&mut tv, &typed("bnczmx"));
        assert_eq!(steps[..5], [Step::Show; 5]);
        assert_eq!(steps[5], Step::Same);
        assert_eq!(tv.view.color_for, ColorFor::MapQ);
        for (k, want) in [
            (b'b', ColorFor::BaseQ),
            (b'n', ColorFor::Nucl),
            (b'c', ColorFor::Col),
            (b'z', ColorFor::ColQ),
        ] {
            after(&mut tv, &[Key::Char(k)]);
            assert_eq!(tv.view.color_for, want);
        }
        after(&mut tv, &typed("vsr.Ci"));
        let v = tv.view;
        assert_eq!(
            (
                v.inverse,
                v.no_skip,
                v.show_name,
                v.is_dot,
                v.color_space,
                v.ins
            ),
            (true, true, true, false, true, false)
        );
        after(&mut tv, &typed("vsr.Ni"));
        let v = tv.view;
        assert_eq!(
            (
                v.inverse,
                v.no_skip,
                v.show_name,
                v.is_dot,
                v.color_space,
                v.ins
            ),
            (false, false, false, true, false, true)
        );
        for (k, status) in [(Key::Esc, 0), (Key::Char(b'q'), 0), (Key::Ctrl(b'c'), 1)] {
            assert_eq!(after(&mut tv, &[k]).1, [Step::Quit(status)]);
        }
    }

    #[test]
    fn what_the_switches_show() {
        let dir = tempfile::tempdir().expect("tmp");
        let mut tv = open(&bam(dir.path()));
        let mut row = |keys: &str, y: usize| {
            tv.view = View {
                row_shift: 0,
                color_for: ColorFor::MapQ,
                color_space: false,
                is_dot: true,
                ins: true,
                no_skip: false,
                show_name: false,
                inverse: false,
                ..tv.view
            };
            let (s, _) = after(&mut tv, &typed(keys));
            lines(&s.picture(&tv).0, 34)[y].trim_end().to_string()
        };
        assert_eq!(
            row("", 3),
            "    ACGTACGTACGGTTTAC>>>ACGTACGT              ACGTACGTACGGTT"
        );
        // the skipped bases as a deletion, the name along the read, no insertion columns
        assert_eq!(
            row("s", 3),
            "    ACGTACGTACGGTTTAC***ACGTACGT              ACGTACGTACGGTT"
        );
        assert_eq!(
            row("r", 3),
            "    READA            >>>                      READD"
        );
        assert_eq!(
            row("i", 3),
            "    ACGTACGTACTTTAC>>>ACGTACGT              ACGTACGTACGGTTTA"
        );
        // the colours, those that fit the bases as dots; without colours the bases
        assert_eq!(
            row("C", 3),
            "    ..........2....1.>>>2.......              ACGTACGTACGGTT"
        );
        assert_eq!(
            row("C.", 3),
            "    31313131312010011>>>21313131              ACGTACGTACGGTT"
        );
        assert_eq!(row("k", 3), "        acgtac**gtacggtttacacgtacgt");
    }

    #[test]
    fn the_goto_window() {
        let dir = tempfile::tempdir().expect("tmp");
        let mut tv = open(&bam(dir.path()));
        let g = [Key::Char(b'g')];
        let keys = |more: &[Key]| [&g[..], &[Key::Ctrl(b'w')], more].concat();
        let (s, steps) = after(&mut tv, &g);
        assert_eq!(steps, [Step::Show]);
        let (p, cursor) = s.picture(&tv);
        let l = lines(&p, 34);
        let bar = format!("+{}+", "-".repeat(56));
        let line = |s: &str| format!("|{s:<56}|");
        // columns 5 to 62 on a screen of 60
        let cut = |s: &str| s[..55].to_string();
        assert_eq!(l[3][5..], cut(&bar));
        assert_eq!(l[4][5..], cut(&line(">chr2  length: 2000")));
        assert_eq!(l[5][5..], cut(&line("")));
        assert_eq!(l[10][5..], cut(&bar));
        assert_eq!(l[11][5..], cut(&line(" Goto: chr2:1")));
        assert_eq!(l[12][5..], cut(&bar));
        assert_eq!(cursor, Some((11, 19)));

        // the list: six of the ten that begin with the text, and signs for the rest
        let list = |tv: &mut TView<'_>, k: &[Key]| -> (Vec<String>, String) {
            let mut e = Vec::new();
            let log = &mut Log::new(&mut e);
            let mut s = Session::start(tv, (80, 34), log).expect("start");
            for &k in k {
                s.key(tv, k, &mut || (80, 34), log).expect("key");
            }
            let l = lines(&s.picture(tv).0, 34);
            (
                l[4..10]
                    .iter()
                    .map(|x| x[6..62].trim_end().to_string())
                    .collect(),
                l[11][13..62].trim_end().to_string(),
            )
        };
        let (l, text) = list(&mut tv, &keys(&typed("chr")));
        assert_eq!(l[0], ">chr1  length: 1000");
        assert_eq!(l[4], format!(" {:<54}|", "chr5  length: 5000"));
        assert_eq!(l[5], format!(" {:<54}v", "chr6  length: 6000"));
        assert_eq!(text, "chr");
        // the first tab takes the first one, the next go on and scroll the list
        let tabs = |n: usize| [typed("chr"), vec![Key::Tab; n]].concat();
        assert_eq!(list(&mut tv, &keys(&tabs(1))).1, "chr1:");
        let (l, text) = list(&mut tv, &keys(&tabs(8)));
        assert_eq!(text, "chr8:");
        assert_eq!(l[0], format!(" {:<54}^", "chr3  length: 3000"));
        assert_eq!(l[1], format!(" {:<54}|", "chr4  length: 4000"));
        assert_eq!(l[5], format!(">{:<54}v", "chr8  length: 8000"));
        assert_eq!(list(&mut tv, &keys(&tabs(11))).1, "chr1:");
        // backwards over the first one: the last, and the list's end
        let back = [typed("chr"), vec![Key::Tab, Key::BackTab]].concat();
        let (l, text) = list(&mut tv, &keys(&back));
        assert_eq!(
            (text.as_str(), l[5].as_str()),
            ("chr10:", ">chr10  length: 10000")
        );
        // the true length above 2^31-1; a name with a colon; nothing found
        assert_eq!(
            list(&mut tv, &keys(&typed("b"))).0[0],
            ">big  length: 4000000000"
        );
        assert_eq!(
            list(&mut tv, &keys(&typed("chr2:77"))).0[0],
            ">chr2  length: 2000"
        );
        let (l, _) = list(&mut tv, &keys(&typed("zz")));
        assert_eq!(l[2], format!("{:17}No references found.", ""));
        // a wrong place says so until the next key, and the window stays
        let wrong = [typed("zz"), vec![Key::Enter]].concat();
        assert_eq!(
            list(&mut tv, &keys(&wrong)).1,
            format!("{:<39}[Invalid]", "zz")
        );
        let wrong = [wrong, vec![Key::Backspace]].concat();
        assert_eq!(list(&mut tv, &keys(&wrong)).1, "z");
        // 48 characters at most
        assert_eq!(
            list(&mut tv, &keys(&typed(&"a".repeat(60)))).1,
            "a".repeat(48)
        );

        // where Enter leads
        for (text, tid, pos) in [("chr3:1,001", 2, 1000), ("=701", 1, 700), ("x:y", 11, 0)] {
            let k = [typed(text), vec![Key::Enter]].concat();
            let (s, _) = after(&mut tv, &keys(&k));
            assert!(matches!(s.open, Open::Nothing), "{text}");
            assert_eq!((tv.curr_tid, tv.left_pos()), (tid, pos), "{text}");
            tv.go_to_start(Some("chr2:1"), &mut Log::new(&mut Vec::new()))
                .expect("start");
        }
        let (s, _) = after(&mut tv, &keys(&[typed("chr3"), vec![Key::Esc]].concat()));
        assert!(matches!(s.open, Open::Nothing));
        assert_eq!((tv.curr_tid, tv.left_pos()), (1, 0));
    }

    #[test]
    fn the_help_window_ends_with_any_key() {
        let dir = tempfile::tempdir().expect("tmp");
        let mut tv = open(&bam(dir.path()));
        let (s, _) = after(&mut tv, &typed("?"));
        // 34 rows: one too few for the window at row 5
        let l = lines(&s.picture(&tv).0, 34);
        assert_eq!(l[4][5..45], format!("+{}+", "-".repeat(38)));
        assert_eq!(
            l[5][5..45],
            format!("|{:<38}|", "         -=-    Help    -=-")
        );
        assert_eq!(l[28][5..45], format!("|{:<38}|", " q          Exit"));
        assert_eq!(l[33][5..45], l[4][5..45]);
        let (s, steps) = after(&mut tv, &typed("?q"));
        assert_eq!(steps, [Step::Show, Step::Show]);
        assert!(matches!(s.open, Open::Nothing));
        // a low screen: from its first row
        let mut g = Grid::new(80, 12);
        draw_help(&mut g, 12);
        assert_eq!(g.at(0, 5).ch, b'+');
    }

    #[test]
    fn the_loop_shows_a_picture_per_change_and_gives_the_status() {
        let dir = tempfile::tempdir().expect("tmp");
        let mut tv = open(&bam(dir.path()));
        let mut e = Vec::new();
        let log = &mut Log::new(&mut e);
        let mut t = Keys {
            to_press: [typed("xl"), vec![Key::Other], typed("q")].concat(),
            size: (40, 10),
            pictures: Vec::new(),
        };
        assert_eq!(run(&mut tv, &mut t, log), Ok(0));
        assert_eq!(t.pictures.len(), 2);
        assert_eq!((tv.view.mcol, tv.view.mrow), (40, 10));
        t.to_press = vec![Key::Ctrl(b'c')];
        assert_eq!(run(&mut tv, &mut t, log), Ok(1));
        // the terminal goes away
        let r = run(&mut tv, &mut t, log).expect_err("no keys");
        assert_eq!(r.0, b"samtools tview: the terminal failed: no more keys\n");
    }

    /// What a terminal shows after `ansi` output: characters and SGR parameters.
    fn terminal(out: &[u8], rows: usize, cols: usize) -> (Vec<Vec<(u8, String)>>, String) {
        let mut scr = vec![vec![(0u8, String::new()); cols]; rows];
        let s = String::from_utf8(out.to_vec()).expect("ascii");
        let (mut y, mut x, mut at, mut rest) = (0, 0, String::new(), String::new());
        for part in s.split("\x1b[").skip(1) {
            let e = part.find(|c: char| c.is_ascii_alphabetic()).expect("end");
            let (p, k) = (&part[..e], part.as_bytes()[e]);
            match k {
                b'H' => {
                    let (a, b) = p.split_once(';').expect("two numbers");
                    y = a.parse::<usize>().expect("row") - 1;
                    x = b.parse::<usize>().expect("column") - 1;
                }
                b'm' => at = p.to_string(),
                _ => rest.push_str(&part[..=e]),
            }
            for c in part[e + 1..].bytes() {
                scr[y][x] = (c, at.clone());
                x += 1;
            }
        }
        rest.push_str(&format!("@{y},{x}"));
        (scr, rest)
    }

    #[test]
    fn a_picture_as_terminal_output() {
        let mut g = Grid::new(6, 9);
        g.text(0, 0, b"1");
        g.put(1, 1, b'A', 1 << 3);
        g.put(1, 2, b'C', 1 << 3 | UNDERLINE);
        g.put(1, 3, 0x1b, 1 << 4);
        g.put(1, 5, b'\xff', 1 << 8);
        let (t, rest) = terminal(&ansi(&g, 3, false, None), 3, 6);
        assert_eq!(rest, "?25l@2,6");
        assert_eq!(t[0][0], (b'1', "0;37;40".into()));
        assert_eq!(t[1][0], (b' ', "0;37;40".into()));
        assert_eq!(t[1][1], (b'A', "0;33;40".into()));
        assert_eq!(t[1][2], (b'C', "0;4;33;40".into()));
        assert_eq!(t[1][3], (b'?', "0;37;40".into()));
        assert_eq!(t[1][5], (b'?', "0;31;40".into()));
        // every cell is written, also in the rows without anything
        assert!(t.iter().flatten().all(|c| c.0 != 0));
        let (t, rest) = terminal(&ansi(&g, 2, true, Some((1, 4))), 2, 6);
        assert_eq!(rest, "?25l?25h@1,4");
        assert_eq!(t[1][1].1, "0;30;43");
        assert_eq!(t[1][3].1, "0;30;47");
        assert_eq!(t[1][5].1, "0;37;41");
        assert_eq!(t[0][0].1, "0;37;40");
        let pairs = |inv| -> Vec<(u8, u8)> { (1..=9).map(|n| sgr(1 << n, inv)).collect() };
        assert_eq!(
            pairs(false).iter().map(|p| p.0).collect::<Vec<_>>(),
            [4, 2, 3, 7, 2, 6, 5, 1, 4]
        );
        assert!(pairs(false).iter().all(|p| p.1 == 0));
        assert_eq!(
            pairs(true).iter().map(|p| p.0).collect::<Vec<_>>(),
            [7, 0, 0, 0, 0, 0, 7, 7, 7]
        );
    }

    #[test]
    fn terminal_events_as_keys() {
        let key = |c, m| key_of(&Event::Key(KeyEvent::new(c, m)));
        let none = KeyModifiers::NONE;
        let ctrl = KeyModifiers::CONTROL;
        assert_eq!(key(KeyCode::Char('g'), none), Some(Key::Char(b'g')));
        assert_eq!(
            key(KeyCode::Char('H'), KeyModifiers::SHIFT),
            Some(Key::Char(b'H'))
        );
        assert_eq!(key(KeyCode::Char('h'), ctrl), Some(Key::Ctrl(b'h')));
        assert_eq!(key(KeyCode::Char('H'), ctrl), Some(Key::Ctrl(b'h')));
        assert_eq!(key(KeyCode::Char('m'), ctrl), Some(Key::Enter));
        // AltGr on a Turkish or German keyboard
        assert_eq!(
            key(KeyCode::Char('{'), ctrl | KeyModifiers::ALT),
            Some(Key::Char(b'{'))
        );
        assert_eq!(key(KeyCode::Char('\u{131}'), none), Some(Key::Other));
        assert_eq!(
            key(KeyCode::Left, KeyModifiers::SHIFT),
            Some(Key::ShiftLeft)
        );
        assert_eq!(key(KeyCode::Left, none), Some(Key::Left));
        assert_eq!(key(KeyCode::F(1), none), Some(Key::Other));
        assert_eq!(key_of(&Event::Resize(10, 10)), Some(Key::Resize));
        assert_eq!(key_of(&Event::FocusLost), None);
        let up = KeyEvent::new_with_kind(KeyCode::Char('q'), none, KeyEventKind::Release);
        assert_eq!(key_of(&Event::Key(up)), None);
    }

    #[test]
    fn library_messages_are_kept_up_to_a_limit() {
        let mut k = Kept(Vec::new());
        for _ in 0..100 {
            k.write_all(&[b'x'; 1000]).expect("write");
        }
        assert_eq!(k.0.len(), 66_000);
    }
}
