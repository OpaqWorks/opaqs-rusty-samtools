//! Standard output buffered the way C stdio buffers `stdout` on Linux (glibc).
//!
//! The commands write stdout through C stdio (`printf`, `fputs`, `fwrite`, `puts`), while
//! htslib's log lines go straight to the unbuffered stderr. When both streams go to the
//! same pipe or file (`2>&1`), where a message lands inside the output depends on when
//! stdio hands its buffer to the kernel; this type reproduces that.
//!
//! Written from a description of glibc's behaviour (`_IO_new_file_xsputn`, `__overflow`,
//! `_IO_file_doallocate`), not from glibc source, none of which is in this tree:
//!
//! * fully buffered (a pipe or a file), block size `B`; line buffered (a terminal), 1024;
//! * the buffer does not exist before the first write (no free space until then);
//! * one [`Write::write`] call is one stdio call and always consumes all its bytes: what
//!   fits goes into the free space; if bytes remain, the buffer is written out (it is
//!   exactly full then, or still absent on the first call), the largest multiple of `B` in
//!   the remainder is written directly (when `B >= 128`; below that all of it), and the rest
//!   is buffered. A buffer that became exactly full is written only when the next byte
//!   arrives or on flush;
//! * line buffered: data that fits and holds a newline goes out through its last newline;
//!   the bytes buffered after a direct write are flushed through their last newline too;
//! * [`Write::flush`] is `fflush`: the buffer goes out and block boundaries count again from
//!   there.
//!
//! Write errors: as in glibc the data of a failed write is dropped (the buffer is emptied,
//! the rest of that call is not buffered) and later calls are accepted and written as usual.
//! One deliberate difference (deviation ledger D11): in glibc `fclose(stdout)` fails only
//! when its own final flush does (`_IO_file_close_it` returns the flush status, not the
//! stream's error flag), so output lost earlier can end in exit 0. Here the FIRST write
//! error is kept and every later [`Write::flush`] reports it, so that `bamtk` ends with
//! `closing standard output failed` and exit 1 whenever any output was lost.
use std::io::{self, Write};

/// A write error kept for later flushes (`io::Error` cannot be cloned).
#[derive(Debug)]
struct Kept {
    kind: io::ErrorKind,
    os: Option<i32>,
    text: String,
}

impl Kept {
    fn of(e: &io::Error) -> Self {
        Self {
            kind: e.kind(),
            os: e.raw_os_error(),
            text: e.to_string(),
        }
    }

    fn to_io(&self) -> io::Error {
        match self.os {
            Some(code) => io::Error::from_raw_os_error(code),
            None => io::Error::new(self.kind, self.text.clone()),
        }
    }
}

/// The block size of a line-buffered stream: a Linux terminal's `st_blksize`.
pub const LINE_BLOCK: usize = 1024;

/// How the stream buffers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Buffering {
    /// A pipe or a file: blocks of this many bytes.
    Full(usize),
    /// A terminal: blocks of [`LINE_BLOCK`] bytes, written out at a newline.
    Line,
}

/// `stdout` as C stdio buffers it, over any sink.
#[derive(Debug)]
pub struct CStdout<W: Write> {
    sink: W,
    line: bool,
    block: usize,
    buf: Vec<u8>,
    /// The buffer exists (allocated by the first write).
    allocated: bool,
    /// The first write error (ledger D11).
    first_err: Option<Kept>,
}

impl<W: Write> CStdout<W> {
    pub fn new(sink: W, mode: Buffering) -> Self {
        let (line, block) = match mode {
            Buffering::Full(b) => (false, b.max(1)),
            Buffering::Line => (true, LINE_BLOCK),
        };
        Self {
            sink,
            line,
            block,
            buf: Vec::new(),
            allocated: false,
            first_err: None,
        }
    }

    fn keep(&mut self, e: &io::Error) {
        if self.first_err.is_none() {
            self.first_err = Some(Kept::of(e));
        }
    }

    /// The sink (for tests).
    pub fn get_ref(&self) -> &W {
        &self.sink
    }

    /// The bytes waiting in the buffer.
    pub fn buffered(&self) -> &[u8] {
        &self.buf
    }

    /// `_IO_do_write` of the buffer: hand it to the sink and empty it, also on failure.
    fn flush_buf(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let r = self.sink.write_all(&self.buf);
        self.buf.clear();
        r
    }

    /// The buffer's free space (none before it exists).
    fn free(&self) -> usize {
        if self.allocated {
            self.block - self.buf.len()
        } else {
            0
        }
    }

    /// One stdio call; `Err` when a write failed (the call's remaining bytes are dropped).
    fn put(&mut self, data: &[u8]) -> io::Result<()> {
        let n = data.len();
        if n == 0 {
            return Ok(());
        }
        let free = self.free();
        if self.line && self.allocated && n <= free {
            // fits: through the last newline goes out with what is buffered
            match data.iter().rposition(|&c| c == b'\n') {
                Some(p) => {
                    self.buf.extend_from_slice(&data[..=p]);
                    self.flush_buf()?;
                    self.buf.extend_from_slice(&data[p + 1..]);
                }
                None => self.buf.extend_from_slice(data),
            }
            return Ok(());
        }
        let k = free.min(n);
        self.buf.extend_from_slice(&data[..k]);
        let rest = &data[k..];
        if rest.is_empty() {
            return Ok(());
        }
        // _IO_OVERFLOW(f, EOF): make the buffer, or write the (exactly full) buffer out
        if self.allocated {
            self.flush_buf()?;
        } else {
            self.allocated = true;
            self.buf.reserve_exact(self.block);
        }
        let direct = if self.block >= 128 {
            rest.len() - rest.len() % self.block
        } else {
            rest.len()
        };
        if direct > 0 {
            self.sink.write_all(&rest[..direct])?;
        }
        let tail = &rest[direct..];
        if self.line {
            // the tail goes in byte by byte through __overflow, which writes at '\n'
            if let Some(p) = tail.iter().rposition(|&c| c == b'\n') {
                self.buf.extend_from_slice(&tail[..=p]);
                self.flush_buf()?;
                self.buf.extend_from_slice(&tail[p + 1..]);
                return Ok(());
            }
        }
        self.buf.extend_from_slice(tail);
        Ok(())
    }
}

impl<W: Write> Write for CStdout<W> {
    /// One C stdio call. Always reports all bytes taken: C callers do not retry, and the
    /// bytes of a failed write are gone (see the module notes).
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if let Err(e) = self.put(data) {
            self.keep(&e);
        }
        Ok(data.len())
    }

    /// `fflush(stdout)`; reports the first write error of the stream, if there was one.
    fn flush(&mut self) -> io::Result<()> {
        if let Err(e) = self.flush_buf().and_then(|()| self.sink.flush()) {
            self.keep(&e);
        }
        match &self.first_err {
            Some(k) => Err(k.to_io()),
            None => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sink that records every write and can be told to fail.
    #[derive(Default)]
    struct Rec {
        writes: Vec<Vec<u8>>,
        fail: bool,
    }

    impl Write for Rec {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            if self.fail {
                return Err(io::Error::other("disk full"));
            }
            self.writes.push(b.to_vec());
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn sizes(s: &CStdout<Rec>) -> Vec<usize> {
        s.get_ref().writes.iter().map(Vec::len).collect()
    }

    fn full(b: usize) -> CStdout<Rec> {
        CStdout::new(Rec::default(), Buffering::Full(b))
    }

    #[test]
    fn first_call_sends_whole_blocks_at_once() {
        let mut s = full(4096);
        s.write_all(&[b'x'; 3 * 4096 + 5]).expect("write");
        assert_eq!(sizes(&s), vec![3 * 4096]);
        assert_eq!(s.buffered().len(), 5);
        let mut s = full(4096);
        s.write_all(&[b'x'; 2 * 4096]).expect("write");
        assert_eq!(sizes(&s), vec![2 * 4096]);
        assert_eq!(s.buffered(), b"");
    }

    #[test]
    fn small_calls_stay_buffered() {
        let mut s = full(4096);
        s.write_all(b"abc").expect("write");
        s.write_all(&[b'y'; 4000]).expect("write");
        assert_eq!(sizes(&s), Vec::<usize>::new());
        assert_eq!(s.buffered().len(), 4003);
    }

    #[test]
    fn an_exactly_full_buffer_waits_for_the_next_byte() {
        let mut s = full(4096);
        s.write_all(b"a").expect("write");
        s.write_all(&[b'b'; 4095]).expect("write");
        assert_eq!(sizes(&s), Vec::<usize>::new(), "full, not yet written");
        s.write_all(b"\n").expect("write");
        assert_eq!(sizes(&s), vec![4096]);
        assert_eq!(s.buffered(), b"\n");
    }

    #[test]
    fn overflow_fills_writes_blocks_directly_and_buffers_the_rest() {
        let mut s = full(4096);
        s.write_all(&[b'a'; 100]).expect("write");
        // 3996 fill the buffer, then 2 * 4096 direct, then 10 buffered
        s.write_all(&[b'b'; 3996 + 2 * 4096 + 10]).expect("write");
        assert_eq!(sizes(&s), vec![4096, 2 * 4096]);
        let w = &s.get_ref().writes;
        assert_eq!(&w[0][..100], &[b'a'; 100][..]);
        assert_eq!(s.buffered(), &[b'b'; 10][..]);
        // below 128 bytes per block nothing is split off: everything left goes direct
        let mut s = full(100);
        s.write_all(b"x").expect("write");
        s.write_all(&[b'y'; 250]).expect("write");
        assert_eq!(sizes(&s), vec![1, 100, 150]);
        assert_eq!(s.buffered(), b"");
    }

    #[test]
    fn flush_resets_the_block_alignment() {
        let mut s = full(4096);
        s.write_all(&[b'a'; 1000]).expect("write");
        s.flush().expect("flush");
        assert_eq!(sizes(&s), vec![1000]);
        // blocks now count from the flush: 4096 more fill the buffer exactly
        s.write_all(&[b'b'; 4096]).expect("write");
        assert_eq!(sizes(&s), vec![1000]);
        s.write_all(b"c").expect("write");
        assert_eq!(sizes(&s), vec![1000, 4096]);
        // the buffer exists now: a large call fills it first
        let mut s = full(4096);
        s.write_all(b"z").expect("write");
        s.flush().expect("flush");
        s.write_all(&[b'q'; 5000]).expect("write");
        assert_eq!(sizes(&s), vec![1, 4096]);
        assert_eq!(s.buffered().len(), 904);
    }

    #[test]
    fn line_mode_writes_through_the_last_newline() {
        let mut s = CStdout::new(Rec::default(), Buffering::Line);
        s.write_all(b"ab").expect("write");
        // the first call: the buffer is made, the tail goes in byte by byte
        assert_eq!(sizes(&s), Vec::<usize>::new());
        s.write_all(b"c\nd\ne").expect("write");
        assert_eq!(s.get_ref().writes, vec![b"abc\nd\n".to_vec()]);
        assert_eq!(s.buffered(), b"e");
        s.write_all(b"fg").expect("write");
        assert_eq!(s.buffered(), b"efg");
        // too big to fit: the fully buffered rule, then the newline rule on the tail
        let mut big = vec![b'x'; 1100];
        big.extend_from_slice(b"y\nz");
        s.write_all(&big).expect("write");
        assert_eq!(sizes(&s), vec![6, 1024, 81]);
        assert_eq!(s.buffered(), b"z");
        let mut s = CStdout::new(Rec::default(), Buffering::Line);
        s.write_all(b"one\ntwo").expect("write");
        assert_eq!(s.get_ref().writes, vec![b"one\n".to_vec()]);
        assert_eq!(s.buffered(), b"two");
    }

    #[test]
    fn a_failed_write_drops_its_data_and_every_later_flush_reports_it() {
        let mut s = full(4096);
        s.write_all(&[b'a'; 10]).expect("write");
        s.sink.fail = true;
        // the full block cannot be written: the call still takes all its bytes
        assert_eq!(s.write(&[b'b'; 5000]).expect("write"), 5000);
        assert!(
            s.buffered().is_empty(),
            "the rest of the failed call is dropped"
        );
        // the sink recovers: later output is written as usual ...
        s.sink.fail = false;
        s.write_all(b"ef").expect("write");
        // ... but the lost bytes are not forgotten (ledger D11): the flush reports them
        let e = s.flush().expect_err("the first error is kept");
        assert_eq!(e.to_string(), "disk full");
        assert_eq!(s.get_ref().writes, vec![b"ef".to_vec()]);
        assert!(s.flush().is_err(), "and it stays reported");
        // a flush with nothing buffered reports it too
        let mut s = full(4096);
        s.sink.fail = true;
        s.write_all(&[b'x'; 4096]).expect("write");
        assert_eq!(s.buffered(), b"");
        assert!(s.flush().is_err());
        // no error, no report
        let mut s = full(4096);
        s.write_all(b"ok").expect("write");
        assert!(s.flush().is_ok());
    }
}
