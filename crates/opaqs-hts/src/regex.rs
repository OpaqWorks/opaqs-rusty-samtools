//! POSIX extended regular expressions as glibc `regcomp(REG_EXTENDED | REG_NOSUB)` /
//! `regexec` treat them in the C locale, for the `=~` / `!~` operators of `hts_expr.c`
//! (`hts_expr.c:823` compiles with `REG_NOSUB`, `:837` calls `regexec(preg, s, 0, NULL, 0)`,
//! so only "is there a match" is ever asked).
//!
//! Syntax `RE_SYNTAX_POSIX_EXTENDED`, as programs on Linux know it:
//! bracket expressions with classes, equivalence classes
//! and collating symbols of one byte; intervals `{m}`, `{m,}`, `{m,n}`, `{,n}`; anchors `^`
//! and `$` anywhere; GNU escapes `\w \W \s \S \b \B \< \> \` \'`; back references `\1`-`\9`
//! checked as glibc checks them (`REG_ESUBREG` unless the group is complete in the same
//! alternative chain); a repetition operator at the start of an expression (pattern, group,
//! branch, or right after an anchor) is
//! `REG_BADRPT`; an unmatched `)` is an ordinary character; the
//! inside of `{...}` is read token by token. Error texts are glibc's
//! `regerror` strings.
//!
//! Back references (ledger D14): a pattern that glibc compiles with a back reference in it
//! is refused (`RegErr::Backref`, "back-references are not supported in
//! OpaqsRustySamtools"): glibc's results there follow quirks of its own matcher.
//!
//! Matching. Without back references a pattern is a regular language, so whether a match
//! exists does not depend on the submatch rules: it is answered by a Pike-VM simulation of
//! the compiled NFA, linear in (program size x subject length), with no recursion (glibc
//! answers these with its DFA). The recursive matcher of earlier versions is kept in the
//! tests as an oracle.
//!
//! Bound (ledger request): intervals are expanded into copies, as glibc does, and a program
//! of more than `MAX_INSTS` instructions is refused with `REG_ESPACE` ("Memory exhausted"),
//! the code glibc returns when such an expansion runs out of memory. glibc itself has no
//! fixed bound; `(a{32767}){32767}` would ask it for about 10^9 tree nodes. The same answer for
//! groups or repeated repetitions more than `MAX_NEST` deep: glibc calls itself for each level
//! and ends in a stack overflow at some depth of its own.
//!
//! The Windows reference build links TRE instead (different wording and a more lenient
//! syntax); this port follows the Linux build (ledger D5).

/// `regcomp` error codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegErr {
    BadPat,
    ECollate,
    ECtype,
    EEscape,
    ESubreg,
    EBrack,
    EParen,
    EBrace,
    BadBr,
    ERange,
    ESpace,
    BadRpt,
    EEnd,
    ESize,
    ERParen,
    /// not a glibc code: a back reference glibc would accept is refused (ledger D14)
    Backref,
    /// not a glibc code: an anchor inside an element glibc expands with copies is refused
    /// (ledger D14 c)
    AnchorInCopy,
}

impl RegErr {
    /// glibc `regerror` text.
    pub fn message(self) -> &'static str {
        match self {
            RegErr::BadPat => "Invalid regular expression",
            RegErr::ECollate => "Invalid collation character",
            RegErr::ECtype => "Invalid character class name",
            RegErr::EEscape => "Trailing backslash",
            RegErr::ESubreg => "Invalid back reference",
            RegErr::EBrack => "Unmatched [, [^, [:, [., or [=",
            RegErr::EParen => "Unmatched ( or \\(",
            RegErr::EBrace => "Unmatched \\{",
            RegErr::BadBr => "Invalid content of \\{\\}",
            RegErr::ERange => "Invalid range end",
            RegErr::ESpace => "Memory exhausted",
            RegErr::BadRpt => "Invalid preceding regular expression",
            RegErr::EEnd => "Premature end of regular expression",
            RegErr::ESize => "Regular expression too big",
            RegErr::ERParen => "Unmatched ) or \\)",
            RegErr::Backref => "back-references are not supported in OpaqsRustySamtools",
            RegErr::AnchorInCopy => {
                "an anchor inside a repeated group is not supported in OpaqsRustySamtools"
            }
        }
    }
}

/// `RE_DUP_MAX`.
const RE_DUP_MAX: u32 = 0x7fff;

/// Largest compiled program (instructions of 12 bytes: 48 MiB); beyond it `REG_ESPACE`.
const MAX_INSTS: usize = 1 << 22;

/// Deepest nesting of groups and of repeated repetitions (`a**`); beyond it `REG_ESPACE`. The
/// parser, the compiler and the release of the tree call themselves once for each level: about
/// 700 bytes of stack each in a release build. The program runs on 64 MiB.
const MAX_NEST: usize = 2000;

/// The name of a class, equivalence class or collating symbol is shorter than this, or the
/// bracket expression counts as not closed.
const LONGEST_NAME: usize = 32;

/// Group number of a group made by a repeated repetition (`a**`): it captures nothing.
const ANON: usize = usize::MAX;

/// A set of bytes.
type Bits = [u64; 4];

fn has(b: &Bits, c: u8) -> bool {
    (b[usize::from(c >> 6)] >> (c & 63)) & 1 != 0
}

fn add(b: &mut Bits, c: u8) {
    b[usize::from(c >> 6)] |= 1u64 << (c & 63);
}

/// Zero-width assertions (glibc ANCHOR tokens).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Anchor {
    Bol,
    Eol,
    WordB,
    NotWordB,
    WordStart,
    WordEnd,
    BufStart,
    BufEnd,
}

#[derive(Debug, Clone)]
enum Atom {
    Byte(u8),
    /// index into `sets`
    Set(usize),
    Group(Box<Node>, usize),
    /// a back reference glibc accepts; never compiled (ledger D14)
    Backref,
    Assert(Anchor),
}

#[derive(Debug, Clone)]
struct Piece {
    atom: Atom,
    min: u32,
    max: Option<u32>,
}

/// An alternation of sequences.
#[derive(Debug, Clone)]
struct Node {
    alts: Vec<Vec<Piece>>,
    /// how many groups lie one inside the other in it
    height: usize,
}

impl Node {
    /// The node of `alts`, or `REG_ESPACE` when its groups nest deeper than `MAX_NEST`.
    fn new(alts: Vec<Vec<Piece>>) -> Result<Self, RegErr> {
        let inside = |p: &Piece| match &p.atom {
            Atom::Group(n, _) => n.height + 1,
            _ => 0,
        };
        let height = alts.iter().flatten().map(inside).max().unwrap_or(0);
        if height > MAX_NEST {
            return Err(RegErr::ESpace);
        }
        Ok(Self { alts, height })
    }
}

/// One instruction of the compiled program. Targets are instruction indexes.
#[derive(Debug, Clone, Copy)]
enum Inst {
    Byte(u8),
    Set(u32),
    Assert(Anchor),
    /// try the first target, then the second
    Split(u32, u32),
    Jmp(u32),
    /// no effect on whether a match exists: the iteration marks of the earlier
    /// capture-tracking machine, kept so that program sizes (and with them the `MAX_INSTS`
    /// bound of ledger D14 b) do not change
    Nop,
    /// the bound of a group: slot `2n` its start, `2n + 1` its end (no effect on whether a
    /// match exists)
    Save(u32),
    Match,
}

/// A compiled pattern.
#[derive(Debug, Clone)]
pub struct Regex {
    prog: Vec<Inst>,
    sets: Vec<Bits>,
    /// `re_nsub`: the number of parenthesised groups
    nsub: usize,
    #[cfg(test)]
    root: Node,
}

struct Parser<'a> {
    p: &'a [u8],
    i: usize,
    ngroups: usize,
    /// `dfa->completed_bkref_map`: bit N-1 is set when group N (N <= 9) is complete and
    /// may be named by a back reference here
    completed: u32,
    sets: Vec<Bits>,
    has_backref: bool,
}

fn is_word(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_'
}

fn class_bits(name: &[u8]) -> Option<Bits> {
    let f: fn(u8) -> bool = match name {
        b"alpha" => |c| c.is_ascii_alphabetic(),
        b"digit" => |c| c.is_ascii_digit(),
        b"alnum" => |c| c.is_ascii_alphanumeric(),
        b"upper" => |c| c.is_ascii_uppercase(),
        b"lower" => |c| c.is_ascii_lowercase(),
        b"space" => |c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'),
        b"blank" => |c| c == b' ' || c == b'\t',
        b"punct" => |c| c.is_ascii_punctuation(),
        b"print" => |c| (0x20..0x7f).contains(&c),
        b"graph" => |c| (0x21..0x7f).contains(&c),
        b"cntrl" => |c| c < 0x20 || c == 0x7f,
        b"xdigit" => |c| c.is_ascii_hexdigit(),
        _ => return None,
    };
    let mut s = [0u64; 4];
    for c in 0..=255u8 {
        if f(c) {
            add(&mut s, c);
        }
    }
    Some(s)
}

/// A character between `{` and `}`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sign {
    Plain(u8),
    /// The `}` that ends the interval.
    Close,
    /// One that means something elsewhere in a pattern.
    Special,
}

/// What may stand in a bracket expression.
#[derive(Debug)]
enum Member {
    Byte(u8),
    /// `[:name:]`, `[=name=]` or `[.name.]`, with the sign inside the brackets.
    Named(u8, Vec<u8>),
}

impl Member {
    /// The one byte a member stands for, where it has to be one.
    fn byte(&self) -> Result<u8, RegErr> {
        match self {
            Self::Byte(c) => Ok(*c),
            Self::Named(_, n) if n.len() == 1 => Ok(n[0]),
            Self::Named(..) => Err(RegErr::ECollate),
        }
    }

    fn is_symbol(&self) -> bool {
        matches!(self, Self::Byte(_) | Self::Named(b'.', _))
    }
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.p.get(self.i).copied()
    }

    fn new_set(&mut self, b: Bits) -> Atom {
        self.sets.push(b);
        Atom::Set(self.sets.len() - 1)
    }

    /// The alternatives of a group. As GNU sed shows, each
    /// alternative after the first starts from the closed groups this alternation
    /// started with, and those of all alternatives are joined afterwards, so a back
    /// reference can only name a group closed earlier in its own alternative chain
    /// (`(a)|\1` and `((a)|\2)` are `REG_ESUBREG`, `((a)|b)\2` is not).
    fn alt(&mut self, depth: usize) -> Result<Node, RegErr> {
        let initial = self.completed;
        let mut alts = vec![self.seq(depth)?];
        while self.peek() == Some(b'|') {
            self.i += 1;
            let accumulated = self.completed;
            self.completed = initial;
            alts.push(self.seq(depth)?);
            self.completed |= accumulated;
        }
        Node::new(alts)
    }

    fn seq(&mut self, depth: usize) -> Result<Vec<Piece>, RegErr> {
        let mut v: Vec<Piece> = Vec::new();
        while let Some(c) = self.peek() {
            match c {
                b'|' => break,
                b')' if depth > 0 => break,
                b'*' | b'+' | b'?' | b'{' => {
                    let Some(last) = v.pop() else {
                        // an operator with nothing to repeat
                        return Err(RegErr::BadRpt);
                    };
                    if matches!(last.atom, Atom::Assert(_)) {
                        // an anchor cannot be repeated
                        return Err(RegErr::BadRpt);
                    }
                    let (min, max) = self.dup_op()?;
                    // a repeated repetition nests (glibc accepts "a**")
                    let inner = if last.min == 1 && last.max == Some(1) {
                        last.atom
                    } else {
                        Atom::Group(Box::new(Node::new(vec![vec![last]])?), ANON)
                    };
                    v.push(Piece {
                        atom: inner,
                        min,
                        max,
                    });
                }
                _ => {
                    let a = self.atom(depth)?;
                    v.push(Piece {
                        atom: a,
                        min: 1,
                        max: Some(1),
                    });
                }
            }
        }
        Ok(v)
    }

    /// The next character of an interval; `None` at the end of the pattern. A backslash makes
    /// a character plain, but for those that are operators with it (`\1` to `\9`, `\<`,
    /// `\w` and so on).
    fn interval_sign(&mut self) -> Option<Sign> {
        let c = self.peek()?;
        self.i += 1;
        if c != b'\\' {
            return Some(match c {
                b'}' => Sign::Close,
                c if b"*+?{|()[.^$".contains(&c) => Sign::Special,
                c => Sign::Plain(c),
            });
        }
        let Some(c) = self.peek() else {
            return Some(Sign::Special);
        };
        self.i += 1;
        let operator = b"123456789<>bB`'wWsS".contains(&c);
        Some(if operator {
            Sign::Special
        } else {
            Sign::Plain(c)
        })
    }

    /// The bounds of an interval behind its `{`: `n}`, `n,}`, `n,m}` or `,m}`. All else is an
    /// error, never text: one for the missing `}` when the pattern ends too soon, one for the
    /// size of a number, one for the rest.
    fn interval(&mut self) -> Result<(u32, Option<u32>), RegErr> {
        // the number before the comma, once there is one, and the number being read
        let mut before: Option<u32> = None;
        let (mut number, mut wrong): (Option<u32>, bool) = (None, false);
        loop {
            match self.interval_sign().ok_or(RegErr::EBrace)? {
                Sign::Close => break,
                Sign::Plain(b',') => {
                    if wrong || before.is_some() {
                        return Err(RegErr::BadBr);
                    }
                    before = Some(number.take().unwrap_or(0));
                }
                Sign::Plain(d @ b'0'..=b'9') => {
                    let n = number.unwrap_or(0) * 10 + u32::from(d - b'0');
                    number = Some(n.min(RE_DUP_MAX + 1));
                }
                Sign::Plain(_) | Sign::Special => wrong = true,
            }
        }
        let bounds = match (before, number) {
            _ if wrong => return Err(RegErr::BadBr),
            (None, None) => return Err(RegErr::BadBr),
            (None, Some(n)) => (n, Some(n)),
            (Some(n), m) => (n, m),
        };
        if bounds.1.is_some_and(|m| m < bounds.0) {
            return Err(RegErr::BadBr);
        }
        if bounds.1.unwrap_or(bounds.0) > RE_DUP_MAX {
            return Err(RegErr::ESize);
        }
        Ok(bounds)
    }

    /// The bounds of the repetition operator here.
    fn dup_op(&mut self) -> Result<(u32, Option<u32>), RegErr> {
        self.i += 1;
        match self.p[self.i - 1] {
            b'*' => Ok((0, None)),
            b'+' => Ok((1, None)),
            b'?' => Ok((0, Some(1))),
            _ => self.interval(),
        }
    }

    fn atom(&mut self, depth: usize) -> Result<Atom, RegErr> {
        let c = self.p[self.i];
        self.i += 1;
        Ok(match c {
            b'.' => {
                let mut s = [!0u64; 4];
                s[0] &= !1;
                self.new_set(s)
            }
            b'^' => Atom::Assert(Anchor::Bol),
            b'$' => Atom::Assert(Anchor::Eol),
            b'(' => {
                if depth >= MAX_NEST {
                    return Err(RegErr::ESpace);
                }
                let n = self.ngroups + 1;
                self.ngroups = n;
                // a repetition right after '(' or '|' is invalid; seq() sees it first
                let inner = self.alt(depth + 1)?;
                if self.peek() != Some(b')') {
                    return Err(RegErr::EParen);
                }
                self.i += 1;
                // only the first nine groups can be named
                if n <= 9 {
                    self.completed |= 1 << (n - 1);
                }
                Atom::Group(Box::new(inner), n)
            }
            b')' => Atom::Byte(b')'),
            b'[' => self.bracket()?,
            b'\\' => {
                let Some(e) = self.peek() else {
                    return Err(RegErr::EEscape);
                };
                self.i += 1;
                match e {
                    b'1'..=b'9' => {
                        let n = e - b'0';
                        if self.completed & (1 << (n - 1)) == 0 {
                            return Err(RegErr::ESubreg);
                        }
                        // valid for glibc: refused once the whole pattern has parsed (D14)
                        self.has_backref = true;
                        Atom::Backref
                    }
                    b'w' | b'W' | b's' | b'S' => {
                        let space = class_bits(b"space").unwrap_or_default();
                        let mut s = [0u64; 4];
                        for c in 0..=255u8 {
                            let inside = if e == b'w' || e == b'W' {
                                is_word(c)
                            } else {
                                has(&space, c)
                            };
                            if inside == e.is_ascii_lowercase() {
                                add(&mut s, c);
                            }
                        }
                        self.new_set(s)
                    }
                    b'b' => Atom::Assert(Anchor::WordB),
                    b'B' => Atom::Assert(Anchor::NotWordB),
                    b'<' => Atom::Assert(Anchor::WordStart),
                    b'>' => Atom::Assert(Anchor::WordEnd),
                    b'`' => Atom::Assert(Anchor::BufStart),
                    b'\'' => Atom::Assert(Anchor::BufEnd),
                    other => Atom::Byte(other),
                }
            }
            other => Atom::Byte(other),
        })
    }

    /// One member of a bracket expression. A `-` stands for itself where a member must follow
    /// (`lead`: the first of all, or the end of a range) and in front of the closing `]`.
    fn member(&mut self, lead: bool) -> Result<Member, RegErr> {
        let c = self.p[self.i];
        let next = self.p.get(self.i + 1).copied();
        self.i += 1;
        match (c, next) {
            (b'[', Some(sign @ (b'.' | b'=' | b':'))) => {
                self.i += 1;
                let rest = &self.p[self.i..];
                let end = rest.windows(2).position(|w| w == [sign, b']']);
                // a name is short, or there is none
                let n = end.filter(|&n| n < LONGEST_NAME).ok_or(RegErr::EBrack)?;
                let name = rest[..n].to_vec();
                self.i += n + 2;
                Ok(Member::Named(sign, name))
            }
            (b'-', next) if !lead && next != Some(b']') => Err(RegErr::ERange),
            _ => Ok(Member::Byte(c)),
        }
    }

    /// The bracket expression behind its `[`.
    fn bracket(&mut self) -> Result<Atom, RegErr> {
        let negated = self.peek() == Some(b'^');
        self.i += usize::from(negated);
        if self.peek().is_none() {
            return Err(RegErr::BadPat);
        }
        let mut set = [0u64; 4];
        let mut lead = true;
        // (a `]` that comes first is a member)
        while lead || self.peek() != Some(b']') {
            if self.peek().is_none() {
                return Err(RegErr::EBrack);
            }
            let from = self.member(lead)?;
            lead = false;
            // only a single character starts a range
            let ahead = (self.peek(), self.p.get(self.i + 1));
            if from.is_symbol() && matches!(ahead, (None, _) | (Some(b'-'), None)) {
                return Err(RegErr::EBrack);
            }
            if from.is_symbol() && ahead.0 == Some(b'-') && ahead.1 != Some(&b']') {
                self.i += 1;
                let to = self.member(true)?;
                if !to.is_symbol() {
                    return Err(RegErr::ERange);
                }
                let (from, to) = (from.byte()?, to.byte()?);
                if from > to {
                    return Err(RegErr::ERange);
                }
                (from..=to).for_each(|c| add(&mut set, c));
            } else if let Member::Named(b':', name) = &from {
                let class = class_bits(name).ok_or(RegErr::ECtype)?;
                set.iter_mut().zip(class).for_each(|(s, c)| *s |= c);
            } else {
                add(&mut set, from.byte()?);
            }
        }
        self.i += 1;
        if negated {
            set = set.map(|s| !s);
        }
        // the end of the text is no character
        set[0] &= !1;
        Ok(self.new_set(set))
    }
}

/// Compiles the tree into a program.
struct Compiler {
    prog: Vec<Inst>,
}

fn idx(v: usize) -> u32 {
    // the program is at most MAX_INSTS long, groups at most a few thousand
    u32::try_from(v).unwrap_or(u32::MAX)
}

impl Compiler {
    fn emit(&mut self, i: Inst) -> Result<usize, RegErr> {
        if self.prog.len() >= MAX_INSTS {
            return Err(RegErr::ESpace);
        }
        self.prog.push(i);
        Ok(self.prog.len() - 1)
    }

    fn here(&self) -> u32 {
        idx(self.prog.len())
    }

    fn node(&mut self, n: &Node) -> Result<(), RegErr> {
        let mut jumps = Vec::new();
        for (k, alt) in n.alts.iter().enumerate() {
            if k + 1 < n.alts.len() {
                let split = self.emit(Inst::Split(0, 0))?;
                self.seq(alt)?;
                jumps.push(self.emit(Inst::Jmp(0))?);
                self.prog[split] = Inst::Split(idx(split + 1), self.here());
            } else {
                self.seq(alt)?;
            }
        }
        let end = self.here();
        for j in jumps {
            self.prog[j] = Inst::Jmp(end);
        }
        Ok(())
    }

    fn seq(&mut self, s: &[Piece]) -> Result<(), RegErr> {
        for p in s {
            self.piece(p)?;
        }
        Ok(())
    }

    /// An optional iteration: `Split(body, out)`, `Nop`, body, `Nop`.
    fn optional(&mut self, a: &Atom) -> Result<usize, RegErr> {
        let split = self.emit(Inst::Split(0, 0))?;
        self.emit(Inst::Nop)?;
        self.atom(a)?;
        self.emit(Inst::Nop)?;
        Ok(split)
    }

    fn piece(&mut self, p: &Piece) -> Result<(), RegErr> {
        for _ in 0..p.min {
            self.atom(&p.atom)?;
        }
        match p.max {
            None => {
                let top = self.here();
                let split = self.optional(&p.atom)?;
                self.emit(Inst::Jmp(top))?;
                self.prog[split] = Inst::Split(idx(split + 1), self.here());
            }
            Some(max) => {
                let mut splits = Vec::new();
                for _ in p.min..max {
                    splits.push(self.optional(&p.atom)?);
                }
                let out = self.here();
                for s in splits {
                    self.prog[s] = Inst::Split(idx(s + 1), out);
                }
            }
        }
        Ok(())
    }

    fn atom(&mut self, a: &Atom) -> Result<(), RegErr> {
        match a {
            Atom::Byte(c) => {
                self.emit(Inst::Byte(*c))?;
            }
            Atom::Set(i) => {
                self.emit(Inst::Set(idx(*i)))?;
            }
            Atom::Assert(x) => {
                self.emit(Inst::Assert(*x))?;
            }
            // regcomp refuses these patterns before compiling them
            Atom::Backref => return Err(RegErr::Backref),
            Atom::Group(inner, n) => {
                if *n == ANON {
                    self.node(inner)?;
                } else {
                    self.emit(Inst::Save(idx(2 * n)))?;
                    self.node(inner)?;
                    self.emit(Inst::Save(idx(2 * n + 1)))?;
                }
            }
        }
        Ok(())
    }
}

/// Does glibc expand `<re>{min,max}` with copies of `<re>`? It does so for the second
/// to `min`-th occurrence, for the optional part when `min > 0` and `max != min`, and for
/// every occurrence after the first optional one: for everything but `{0}`, `?`, `*`, `{1}`.
fn copied(min: u32, max: Option<u32>) -> bool {
    !matches!((min, max), (0, Some(0 | 1) | None) | (1, Some(1)))
}

/// Is there an anchor in this element? One under `{0}` is gone (glibc drops the element).
fn atom_has_anchor(a: &Atom) -> bool {
    match a {
        Atom::Assert(_) => true,
        Atom::Group(n, _) => n
            .alts
            .iter()
            .flatten()
            .any(|p| p.max != Some(0) && atom_has_anchor(&p.atom)),
        Atom::Byte(_) | Atom::Set(_) | Atom::Backref => false,
    }
}

/// Ledger D14 c): an anchor inside an element that glibc expands with copies ([`copied`]).
/// `duplicate_tree` marks every node of a copy `duplicated`, and `calc_eclosure_iter` gives
/// an anchor its constraint only when the node after it is not marked so (the mark is meant
/// for nodes it has cloned itself). An anchor followed by a copy therefore constrains
/// nothing: with `regcomp(REG_NOSUB)` glibc matches `(^a)+b` against "aab" and `(a$){2}`
/// against "aa" (seen with GNU sed and GNU find). Which anchors are hit depends on the shape
/// of glibc's tree; every anchor outside such an element is followed by a node that is not a
/// copy. A pattern of this kind is refused rather than answered differently from glibc.
fn anchor_in_copy(n: &Node) -> bool {
    n.alts.iter().flatten().any(|p| {
        p.max != Some(0)
            && ((copied(p.min, p.max) && atom_has_anchor(&p.atom))
                || matches!(&p.atom, Atom::Group(g, _) if anchor_in_copy(g)))
    })
}

/// `regcomp(preg, pattern, REG_EXTENDED | REG_NOSUB)` on the C string `pattern`.
pub fn regcomp(pattern: &[u8]) -> Result<Regex, RegErr> {
    let pattern = &pattern[..pattern
        .iter()
        .position(|&c| c == 0)
        .unwrap_or(pattern.len())];
    let mut p = Parser {
        p: pattern,
        i: 0,
        ngroups: 0,
        completed: 0,
        sets: Vec::new(),
        has_backref: false,
    };
    let root = p.alt(0)?;
    if p.i < pattern.len() {
        // a ')' at top level is consumed as an ordinary byte by seq(), so this is not reached
        return Err(RegErr::ERParen);
    }
    // ledger D14: every glibc compile error above wins; a pattern glibc would compile with a
    // back reference in it is refused before any program is built (so before REG_ESPACE)
    if p.has_backref {
        return Err(RegErr::Backref);
    }
    if anchor_in_copy(&root) {
        return Err(RegErr::AnchorInCopy);
    }
    let mut c = Compiler { prog: Vec::new() };
    c.node(&root)?;
    c.emit(Inst::Match)?;
    Ok(Regex {
        prog: c.prog,
        sets: p.sets,
        nsub: p.ngroups,
        #[cfg(test)]
        root,
    })
}

fn holds(a: Anchor, s: &[u8], pos: usize) -> bool {
    let word_before = pos > 0 && is_word(s[pos - 1]);
    let word_after = s.get(pos).is_some_and(|&c| is_word(c));
    match a {
        Anchor::Bol | Anchor::BufStart => pos == 0,
        Anchor::Eol | Anchor::BufEnd => pos == s.len(),
        Anchor::WordB => word_before != word_after,
        Anchor::NotWordB => word_before == word_after,
        Anchor::WordStart => !word_before && word_after,
        Anchor::WordEnd => word_before && !word_after,
    }
}

impl Regex {
    /// `regexec(preg, s, 0, NULL, 0) == 0` on the C string `s`.
    pub fn is_match(&self, s: &[u8]) -> bool {
        let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
        self.pike(s)
    }

    /// Follows the empty transitions from `pc` at `pos`; consuming instructions reached are
    /// added to `list`. True when `Match` is reached.
    fn closure(
        &self,
        pc: usize,
        s: &[u8],
        pos: usize,
        seen: &mut [usize],
        list: &mut Vec<usize>,
        stack: &mut Vec<usize>,
    ) -> bool {
        stack.push(pc);
        while let Some(pc) = stack.pop() {
            if seen[pc] == pos {
                continue;
            }
            seen[pc] = pos;
            match self.prog[pc] {
                Inst::Byte(_) | Inst::Set(_) => list.push(pc),
                Inst::Match => {
                    stack.clear();
                    return true;
                }
                Inst::Jmp(x) => stack.push(x as usize),
                Inst::Split(x, y) => {
                    stack.push(y as usize);
                    stack.push(x as usize);
                }
                Inst::Assert(a) => {
                    if holds(a, s, pos) {
                        stack.push(pc + 1);
                    }
                }
                // registers do not change which positions are reachable; an empty optional
                // iteration reaches the same state as skipping it
                Inst::Nop | Inst::Save(_) => {
                    stack.push(pc + 1);
                }
            }
        }
        false
    }

    /// `re_nsub`.
    pub fn nsub(&self) -> usize {
        self.nsub
    }

    /// `regexec(preg, s, nmatch, pmatch, 0)` on the C string `s` (compiled without
    /// `REG_NOSUB`): `None` for `REG_NOMATCH`, else `nmatch` pairs `(rm_so, rm_eo)`, -1 for
    /// a group that took no part and for every index past `re_nsub`.
    ///
    /// The whole match is the leftmost-longest one, as glibc's `re_search_internal` finds
    /// it. The groups are those of the first path, in the priority order of the program
    /// (an alternative before the next, a repetition taking one more iteration before
    /// stopping), that matches exactly that span: the path glibc's `set_regs` /
    /// `proceed_next_node` follows when there is no back reference (written from knowledge
    /// of glibc `posix/regexec.c`; for a pattern whose groups can split one match in more
    /// than one way the POSIX rules, which the Windows build's TRE follows, may give other
    /// groups: ledger D5). A group inside a repetition holds its last iteration's bounds.
    pub fn exec(&self, s: &[u8], nmatch: usize) -> Option<Vec<(i64, i64)>> {
        let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
        let (st, en) = (0..=s.len()).find_map(|st| self.longest_from(s, st).map(|e| (st, e)))?;
        let caps = self.captures(s, st, en);
        let mut out = vec![(-1i64, -1i64); nmatch];
        for (i, o) in out.iter_mut().enumerate() {
            if i == 0 {
                *o = (st as i64, en as i64);
            } else if i <= self.nsub {
                let (a, b) = (caps[2 * i], caps[2 * i + 1]);
                if a >= 0 && b >= 0 {
                    *o = (a, b);
                }
            }
        }
        Some(out)
    }

    /// Every empty transition from `pc` at `pos`, the consuming instructions reached added
    /// to `list` (in no particular order); true when `Match` is among them.
    fn closure_all(
        &self,
        pc: usize,
        s: &[u8],
        pos: usize,
        seen: &mut [usize],
        list: &mut Vec<usize>,
        stack: &mut Vec<usize>,
    ) -> bool {
        let mut hit = false;
        stack.push(pc);
        while let Some(pc) = stack.pop() {
            if seen[pc] == pos {
                continue;
            }
            seen[pc] = pos;
            match self.prog[pc] {
                Inst::Byte(_) | Inst::Set(_) => list.push(pc),
                Inst::Match => hit = true,
                Inst::Jmp(x) => stack.push(x as usize),
                Inst::Split(x, y) => {
                    stack.push(y as usize);
                    stack.push(x as usize);
                }
                Inst::Assert(a) => {
                    if holds(a, s, pos) {
                        stack.push(pc + 1);
                    }
                }
                Inst::Nop | Inst::Save(_) => stack.push(pc + 1),
            }
        }
        hit
    }

    /// The end of the longest match that starts at `st`.
    fn longest_from(&self, s: &[u8], st: usize) -> Option<usize> {
        let mut seen = vec![usize::MAX; self.prog.len()];
        let (mut cur, mut next, mut stack) = (Vec::new(), Vec::new(), Vec::new());
        let mut best = None;
        if self.closure_all(0, s, st, &mut seen, &mut cur, &mut stack) {
            best = Some(st);
        }
        let mut pos = st;
        while !cur.is_empty() {
            let Some(&c) = s.get(pos) else { break };
            next.clear();
            let mut hit = false;
            for &pc in &cur {
                let ok = match self.prog[pc] {
                    Inst::Byte(b) => b == c,
                    Inst::Set(i) => has(&self.sets[i as usize], c),
                    _ => false,
                };
                if ok {
                    hit |= self.closure_all(pc + 1, s, pos + 1, &mut seen, &mut next, &mut stack);
                }
            }
            pos += 1;
            if hit {
                best = Some(pos);
            }
            std::mem::swap(&mut cur, &mut next);
        }
        best
    }

    /// The registers of the first path in priority order from `st` that reaches `Match` at
    /// exactly `en` (a Pike VM whose threads keep their order).
    fn captures(&self, s: &[u8], st: usize, en: usize) -> Vec<i64> {
        type Thread = (usize, Vec<i64>);
        let slots = 2 * (self.nsub + 1);
        let mut seen = vec![usize::MAX; self.prog.len()];
        // the closure in priority order: consuming threads appended to `list`; the registers
        // of the first `Match` when `pos == en`
        let close = |pc: usize,
                     caps: Vec<i64>,
                     pos: usize,
                     seen: &mut Vec<usize>,
                     list: &mut Vec<Thread>|
         -> Option<Vec<i64>> {
            let mut stack: Vec<Thread> = vec![(pc, caps)];
            while let Some((pc, mut caps)) = stack.pop() {
                if seen[pc] == pos {
                    continue;
                }
                seen[pc] = pos;
                match self.prog[pc] {
                    Inst::Byte(_) | Inst::Set(_) => list.push((pc, caps)),
                    Inst::Match => {
                        if pos == en {
                            return Some(caps);
                        }
                    }
                    Inst::Jmp(x) => stack.push((x as usize, caps)),
                    Inst::Split(x, y) => {
                        stack.push((y as usize, caps.clone()));
                        stack.push((x as usize, caps));
                    }
                    Inst::Assert(a) => {
                        if holds(a, s, pos) {
                            stack.push((pc + 1, caps));
                        }
                    }
                    Inst::Nop => stack.push((pc + 1, caps)),
                    Inst::Save(k) => {
                        if let Some(c) = caps.get_mut(k as usize) {
                            *c = pos as i64;
                        }
                        stack.push((pc + 1, caps));
                    }
                }
            }
            None
        };
        let mut cur: Vec<Thread> = Vec::new();
        if let Some(c) = close(0, vec![-1; slots], st, &mut seen, &mut cur) {
            return c;
        }
        let mut pos = st;
        while pos < en && !cur.is_empty() {
            let c = s[pos];
            let mut next: Vec<Thread> = Vec::new();
            for (pc, caps) in std::mem::take(&mut cur) {
                let ok = match self.prog[pc] {
                    Inst::Byte(b) => b == c,
                    Inst::Set(i) => has(&self.sets[i as usize], c),
                    _ => false,
                };
                if ok && let Some(m) = close(pc + 1, caps, pos + 1, &mut seen, &mut next) {
                    return m;
                }
            }
            pos += 1;
            cur = next;
        }
        // not reached: longest_from proved a path to `en`
        vec![-1; slots]
    }

    /// Pike-VM search for a pattern without back references.
    fn pike(&self, s: &[u8]) -> bool {
        let mut seen = vec![usize::MAX; self.prog.len()];
        let mut cur: Vec<usize> = Vec::new();
        let mut next: Vec<usize> = Vec::new();
        let mut stack: Vec<usize> = Vec::new();
        for pos in 0..=s.len() {
            // a match may start at every position
            if self.closure(0, s, pos, &mut seen, &mut cur, &mut stack) {
                return true;
            }
            let Some(&c) = s.get(pos) else { break };
            next.clear();
            for &pc in &cur {
                let ok = match self.prog[pc] {
                    Inst::Byte(b) => b == c,
                    Inst::Set(i) => has(&self.sets[i as usize], c),
                    _ => false,
                };
                if ok && self.closure(pc + 1, s, pos + 1, &mut seen, &mut next, &mut stack) {
                    return true;
                }
            }
            std::mem::swap(&mut cur, &mut next);
        }
        false
    }
}

/// The recursive matcher of earlier versions (its capture registers dropped with the back
/// references, ledger D14), kept as the oracle of the tests: it walks the parse tree, the
/// Pike VM the compiled program.
#[cfg(test)]
mod oracle {
    use super::{Atom, Node, Piece, Regex, has, holds};

    struct M<'a> {
        s: &'a [u8],
        sets: &'a [super::Bits],
    }

    impl M<'_> {
        fn node(
            &mut self,
            n: &Node,
            pos: usize,
            k: &mut dyn FnMut(&mut Self, usize) -> bool,
        ) -> bool {
            for alt in &n.alts {
                if self.seq(alt, 0, pos, k) {
                    return true;
                }
            }
            false
        }

        fn seq(
            &mut self,
            seq: &[Piece],
            i: usize,
            pos: usize,
            k: &mut dyn FnMut(&mut Self, usize) -> bool,
        ) -> bool {
            if i == seq.len() {
                return k(self, pos);
            }
            let p = &seq[i];
            self.rep(p, 0, pos, &mut |m: &mut Self, q| m.seq(seq, i + 1, q, k))
        }

        fn rep(
            &mut self,
            p: &Piece,
            count: u32,
            pos: usize,
            k: &mut dyn FnMut(&mut Self, usize) -> bool,
        ) -> bool {
            let can_more = p.max.is_none_or(|m| count < m);
            if can_more
                && self.atom(&p.atom, pos, &mut |m: &mut Self, q| {
                    if q == pos && count >= p.min {
                        return false;
                    }
                    m.rep(p, count + 1, q, k)
                })
            {
                return true;
            }
            count >= p.min && k(self, pos)
        }

        fn atom(
            &mut self,
            a: &Atom,
            pos: usize,
            k: &mut dyn FnMut(&mut Self, usize) -> bool,
        ) -> bool {
            let s = self.s;
            let at = |i: usize| s.get(i).copied();
            match a {
                Atom::Byte(c) => at(pos) == Some(*c) && k(self, pos + 1),
                Atom::Set(i) => at(pos).is_some_and(|c| has(&self.sets[*i], c)) && k(self, pos + 1),
                Atom::Assert(x) => holds(*x, s, pos) && k(self, pos),
                // never in a compiled pattern
                Atom::Backref => false,
                Atom::Group(inner, _) => self.node(inner, pos, k),
            }
        }
    }

    pub fn is_match(r: &Regex, s: &[u8]) -> bool {
        for start in 0..=s.len() {
            let mut m = M { s, sets: &r.sets };
            if m.node(&r.root, start, &mut |_, _| true) {
                return true;
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(p: &str, s: &str) -> bool {
        regcomp(p.as_bytes())
            .expect("compiles")
            .is_match(s.as_bytes())
    }

    fn ex(p: &str, s: &str, n: usize) -> Option<Vec<(i64, i64)>> {
        regcomp(p.as_bytes())
            .expect("compiles")
            .exec(s.as_bytes(), n)
    }

    #[test]
    fn exec_gives_leftmost_longest_and_the_groups_of_the_first_path() {
        assert_eq!(
            ex("([0-9]+):([0-9]+)$", "ab:12:34", 3),
            Some(vec![(3, 8), (3, 5), (6, 8)])
        );
        // markdup's barcode pattern: the eighth field, colons allowed in it
        let bc = "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)";
        assert_eq!(
            ex(bc, "a:b:c:d:e:f:g:ACGT", 2),
            Some(vec![(0, 18), (14, 18)])
        );
        assert_eq!(
            ex(bc, "a:b:c:d:e:f:g:AC:GT@x", 2),
            Some(vec![(0, 19), (14, 19)])
        );
        assert_eq!(ex(bc, "a:b:c:d:e:f:g", 2), None);
        // the leftmost start wins over a longer match further right; then the longest end
        assert_eq!(ex("a+|b+c", "abbbc", 1), Some(vec![(0, 1)]));
        assert_eq!(ex("a|ab", "ab", 1), Some(vec![(0, 2)]));
        // priority order inside the fixed span
        assert_eq!(
            ex("(a|ab)(c|bcd)(d*)", "abcd", 4),
            Some(vec![(0, 4), (0, 1), (1, 4), (4, 4)])
        );
        assert_eq!(ex("(a*)(a*)", "aaa", 3), Some(vec![(0, 3), (0, 3), (3, 3)]));
        // a group that took no part, and indexes past re_nsub
        assert_eq!(
            ex("x(y)?", "x", 4),
            Some(vec![(0, 1), (-1, -1), (-1, -1), (-1, -1)])
        );
        // a group in a repetition: its last iteration
        assert_eq!(ex("(a|b)*", "abb", 2), Some(vec![(0, 3), (2, 3)]));
        assert_eq!(ex("(a*)*", "b", 2).map(|v| v[0]), Some((0, 0)));
        assert_eq!(regcomp(b"(a)(b(c))").expect("c").nsub(), 3);
    }

    #[test]
    fn matches_like_posix_ere() {
        assert!(m("r1$", "r1"));
        assert!(m("^r", "r1"));
        assert!(!m("R", "r1"));
        assert!(m("a|b", "xb"));
        assert!(m("x|", "r1"));
        assert!(m("()", "r1"));
        assert!(m("r{1}1", "r1"));
        assert!(m("r{,2}", "q"));
        assert!(m("(ab)+c", "xababc"));
        assert!(!m("^(ab)+$", "aba"));
        assert!(m("[[:digit:]]+", "a12"));
        assert!(m("[^a-c]", "abcd"));
        assert!(!m("[^a-d]", "abcd"));
        assert!(m("[]a]", "]"));
        assert!(m("a-", "a-"));
        assert!(m("\\w1", "r1"));
        assert!(!m("r\\b", "r1"));
        assert!(m("a**", "aaa"));
        assert!(m("(a*)*b", "aab"));
        assert!(m(".", "x"));
        assert!(!m(".", ""));
        assert!(m(")", ")"));
        assert!(m("[a-]", "-"));
        assert!(m("[[:alpha:]-]", "-"));
        assert!(m("[--z]", "q"));
        assert!(m("[]-a]", "^"));
        assert!(m("[a^]", "^"));
        assert!(m("(^)*a", "a"));
    }

    #[test]
    fn errors_are_glibcs() {
        let e = |p: &str| regcomp(p.as_bytes()).err().map(RegErr::message);
        assert_eq!(e("[a"), Some("Unmatched [, [^, [:, [., or [="));
        assert_eq!(e("r(1"), Some("Unmatched ( or \\("));
        assert_eq!(e("\\"), Some("Trailing backslash"));
        assert_eq!(e("r{2,1}"), Some("Invalid content of \\{\\}"));
        assert_eq!(e("[[:foo:]]"), Some("Invalid character class name"));
        assert_eq!(e("a{1"), Some("Unmatched \\{"));
        assert_eq!(e("(a)\\2"), Some("Invalid back reference"));
        assert_eq!(e("+r"), Some("Invalid preceding regular expression"));
        assert_eq!(e("{1}"), Some("Invalid preceding regular expression"));
        assert_eq!(e("a|*"), Some("Invalid preceding regular expression"));
        assert_eq!(e("[b-a]"), Some("Invalid range end"));
        assert_eq!(e("a{99999}"), Some("Regular expression too big"));
    }

    /// A3: a repetition right after an anchor (`parse_expression` returns after an ANCHOR).
    #[test]
    fn repetition_after_an_anchor_is_badrpt() {
        for p in [
            "^*", "a$*", "\\<+", "\\b?", "\\B*", "\\>{2}", "\\`*", "\\'+", "x^?",
        ] {
            assert_eq!(regcomp(p.as_bytes()).err(), Some(RegErr::BadRpt), "{p}");
        }
    }

    /// A3: the bracket rules of `parse_bracket_exp` / `parse_bracket_element`.
    #[test]
    fn bracket_hyphen_and_range_rules() {
        let e = |p: &str| regcomp(p.as_bytes()).err();
        assert_eq!(e("[a-c-e]"), Some(RegErr::ERange));
        assert_eq!(e("[A-Za-z0-9-_]"), Some(RegErr::ERange));
        assert_eq!(e("[[:alpha:]-z]"), Some(RegErr::ERange));
        assert_eq!(e("[a-[:alpha:]]"), Some(RegErr::ERange));
        assert_eq!(e("[a-[:nosuch:]]"), Some(RegErr::ERange));
        assert_eq!(e("[a-[=b=]]"), Some(RegErr::ERange));
        assert_eq!(e("[[=a=]-z]"), Some(RegErr::ERange));
        let long = format!("[[:{}:]]", "a".repeat(32));
        assert_eq!(e(&long), Some(RegErr::EBrack));
        let just = format!("[[:{}:]]", "a".repeat(31));
        assert_eq!(e(&just), Some(RegErr::ECtype));
        assert_eq!(e("[a-[.bc.]]"), Some(RegErr::ECollate));
        assert_eq!(e("[a-"), Some(RegErr::EBrack));
        assert!(m("[a-[.c.]]", "b"));
        assert!(m("[a-b-]", "-"));
    }

    /// A2: the program-size bound.
    #[test]
    fn huge_expansion_is_espace() {
        assert_eq!(regcomp(b"(a{32767}){32767}").err(), Some(RegErr::ESpace));
        assert!(m("^a{32767}$", &"a".repeat(32767)));
    }

    /// The bound of the nesting, for groups, repeated repetitions and both together.
    #[test]
    fn deep_nesting_is_espace() {
        let t = std::thread::Builder::new().stack_size(64 << 20).spawn(|| {
            let groups = |n: usize| format!("^{}a{}$", "(".repeat(n), ")".repeat(n));
            assert!(m(&groups(MAX_NEST), "a"));
            assert_eq!(
                regcomp(groups(MAX_NEST + 1).as_bytes()).err(),
                Some(RegErr::ESpace)
            );
            assert_eq!(
                regcomp("(".repeat(100_000).as_bytes()).err(),
                Some(RegErr::ESpace)
            );
            // the first repetition is the atom's own
            let reps = |n: usize| format!("^a{}$", "{0,1}".repeat(n + 1));
            assert!(m(&reps(MAX_NEST - 1), "a"));
            assert_eq!(
                regcomp(reps(100_000).as_bytes()).err(),
                Some(RegErr::ESpace)
            );
            let half = MAX_NEST / 2 + 1;
            let both = "(".repeat(half) + "a" + &"{0,1}".repeat(half) + &")".repeat(half);
            assert_eq!(regcomp(both.as_bytes()).err(), Some(RegErr::ESpace));
        });
        t.expect("spawn").join().expect("no panic");
    }

    /// A2: no recursion per subject byte, no exponential backtracking.
    #[test]
    fn long_subjects_and_pathological_patterns() {
        let mut s = "A".repeat(5000);
        s.push('T');
        assert!(m("A.*T", &s));
        let mut evil = "a".repeat(40);
        evil.push('b');
        assert!(!m("^(a|aa)+$", &evil));
        let mut big = "A".repeat(300_000);
        big.push('T');
        assert!(m("A.*T", &big));
        assert!(!m("A.*G", &big));
        assert!(m("^(A|AA)+T$", &big));
    }

    /// G1 (ledger D14): a back reference glibc accepts is refused with the port's own text;
    /// one glibc rejects gives `REG_ESUBREG`, under glibc's alternative-chain rule (checked
    /// against GNU sed: `(a)|\1`, `(a)|b\1`, `((a)|\2)` and `(a\1)` are "Invalid back
    /// reference"; `((a)|b)\2`, `(a)(b|\1)` and `(a){0}\1` compile).
    #[test]
    fn back_references_are_refused_or_glibc_errors() {
        let e = |p: &str| regcomp(p.as_bytes()).err();
        for p in [
            "(r)\\1",
            "(^)*\\1",
            "()*\\1",
            "(a*)*\\1",
            "(a+){2}\\1",
            "((a)|b)\\2",
            "(a)(b|\\1)",
            "(a){0}\\1",
            "(a)\\1(",
        ] {
            let want = if p.ends_with('(') {
                RegErr::EParen
            } else {
                RegErr::Backref
            };
            assert_eq!(e(p), Some(want), "{p}");
        }
        for p in [
            "(a)|\\1",
            "(a)|b\\1",
            "((a)|\\2)",
            "(a\\1)",
            "\\1",
            "(a)\\2",
            "(a)(b)(c)(d)(e)(f)(g)(h)(i)(j)\\9x|\\1",
        ] {
            assert_eq!(e(p), Some(RegErr::ESubreg), "{p}");
        }
        assert_eq!(
            RegErr::Backref.message(),
            "back-references are not supported in OpaqsRustySamtools"
        );
    }

    /// Ledger D14 c): an anchor inside an element glibc expands with copies is refused; a
    /// repetition glibc builds without copies (`*`, `?`, `{1}`, `{0}`), an anchor outside the
    /// repeated element, and an anchor under `{0}` are not. glibc's own errors come first.
    #[test]
    fn an_anchor_inside_a_copied_element_is_refused() {
        let e = |p: &str| regcomp(p.as_bytes()).err();
        for p in [
            "(^a)+b",
            "(^a|b)+a[^a]",
            "(a$){2}",
            "(a|^){2}b",
            "(\\ba){2}",
            "(\\<a)+",
            "(a\\>){1,}",
            "(a\\B){0,2}",
            "(\\`a){2,3}",
            "(a\\'){1,2}",
            "((^a)*b){2}",
            "((^a)b)+",
            "(^a)*{2}",
            "(^a)*+",
            "x((a|(b$))c){3}",
        ] {
            assert_eq!(e(p), Some(RegErr::AnchorInCopy), "{p}");
        }
        for p in [
            "(^a)*b",
            "(^a)?b",
            "(^a){1}b",
            "(^a){0}b",
            "(^a){0,1}b",
            "(^a){0,}b",
            "^(a|b)+$",
            "(^|a)b{2}",
            "(^a{2})*",
            "((^a){0}b)+",
            "(^a)+{0}",
            "^a+$",
            "\\<(a|b){2,3}\\>",
        ] {
            assert_eq!(e(p), None, "{p}");
        }
        // glibc's own compile errors win, and so does the back-reference refusal
        assert_eq!(e("(^a)+("), Some(RegErr::EParen));
        assert_eq!(e("(^a)+[b"), Some(RegErr::EBrack));
        assert_eq!(e("(^a)+\\1"), Some(RegErr::Backref));
        assert_eq!(
            RegErr::AnchorInCopy.message(),
            "an anchor inside a repeated group is not supported in OpaqsRustySamtools"
        );
    }

    /// G2: `fetch_number` reads tokens (checked against GNU sed): `\,` ends a number like
    /// `,`; `\}` is a CHARACTER, so the interval runs to the end of the pattern.
    #[test]
    fn interval_numbers_are_read_by_tokens() {
        let e = |p: &str| regcomp(p.as_bytes()).err();
        assert!(m("^a{1\\,2}$", "aa"));
        assert!(!m("^a{1\\,2}$", "aaa"));
        assert!(m("^a{\\,2}$", ""));
        assert_eq!(e("a{1\\}"), Some(RegErr::EBrace));
        assert_eq!(e("a{1,2\\}"), Some(RegErr::EBrace));
        assert_eq!(e("a{1\\}x}"), Some(RegErr::BadBr));
        assert_eq!(e("a{1,2,3}"), Some(RegErr::BadBr));
        assert_eq!(e("a{}"), Some(RegErr::BadBr));
        assert_eq!(e("a{"), Some(RegErr::EBrace));
        assert_eq!(e("a{,"), Some(RegErr::EBrace));
        assert_eq!(e("a{1\\"), Some(RegErr::EBrace));
        assert_eq!(e("a{99999,1}"), Some(RegErr::BadBr));
        assert_eq!(e("a{1,99999}"), Some(RegErr::ESize));
        assert_eq!(e("a{\\1}"), Some(RegErr::BadBr));
        assert!(m("^a{,}$", "aaaa"));
    }

    /// G3: `[` or `[^` at the very end is `REG_BADPAT`; later ends stay `REG_EBRACK`.
    #[test]
    fn bracket_at_the_very_end_is_badpat() {
        let e = |p: &str| regcomp(p.as_bytes()).err();
        assert_eq!(e("["), Some(RegErr::BadPat));
        assert_eq!(e("a[^"), Some(RegErr::BadPat));
        assert_eq!(e("[^a"), Some(RegErr::EBrack));
        assert_eq!(e("[]"), Some(RegErr::EBrack));
        assert_eq!(e("[^]"), Some(RegErr::EBrack));
    }

    /// A2: the new machines agree with the recursive matcher on random small cases.
    #[test]
    fn machines_agree_with_the_recursive_oracle() {
        const TOK: [&str; 30] = [
            "a", "b", "_", ".", "(", ")", "(", ")", "|", "*", "+", "?", "{2}", "{0,1}", "{1,}",
            "{,2}", "[ab]", "[^a]", "[a-b_]", "^", "$", "\\b", "\\B", "\\<", "\\>", "\\1", "\\2",
            "\\w", "a", "b",
        ];
        const SUBJ: [u8; 4] = *b"ab_ ";
        let mut x: u64 = 0x2026_1120_5eed;
        let mut next = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            usize::try_from(x % n).expect("small")
        };
        let (mut compiled, mut refused) = (0, 0);
        for _ in 0..20_000 {
            // a third of the patterns open with a group, so that "\1" can compile
            const GROUPS: [&str; 6] = ["(a)", "(a|b)", "(a*)", "(b+|)", "(a|ab)", "()"];
            let mut pat = String::new();
            if next(3) == 0 {
                pat.push_str(GROUPS[next(6)]);
            }
            let n = 1 + next(7);
            pat.extend((0..n).map(|_| TOK[next(30)]));
            let r = match regcomp(pat.as_bytes()) {
                Ok(r) => r,
                Err(e) => {
                    refused += usize::from(e == RegErr::Backref);
                    continue;
                }
            };
            compiled += 1;
            for _ in 0..6 {
                let l = next(7);
                let s: Vec<u8> = (0..l).map(|_| SUBJ[next(4)]).collect();
                assert_eq!(
                    r.is_match(&s),
                    oracle::is_match(&r, &s),
                    "pattern {pat:?} subject {:?}",
                    String::from_utf8_lossy(&s)
                );
            }
        }
        assert!(compiled > 2000 && refused > 100, "{compiled} {refused}");
    }
}
