//! The worker threads of `-@ N` (htslib's `thread_pool.c`, reduced to what the port needs).
//!
//! A [`Pool`] runs closures on up to N threads. Each closure is handed over with
//! [`Pool::submit`], which returns a [`Ticket`]; the caller keeps its tickets in a queue and
//! redeems them in the order it made them, so results come back in order whatever the
//! workers do. How many tickets are out at a time is the caller's bound.
//!
//! Three properties make it safe to use anywhere:
//!
//! * [`Ticket::wait`] runs the closure on the calling thread when no worker has begun it.
//!   So nothing can wait for a worker that does not come (none could be started, all are
//!   busy waiting themselves): there is no deadlock to construct. When one has, the caller
//!   does other jobs until the result is there.
//! * A ticket that is dropped withdraws its closure; a closure that already runs is left to
//!   finish and its result is thrown away. Closures own their input, so nothing dangles.
//! * The last clone of a `Pool` to go stops the workers and joins them. No closure blocks
//!   (they only compute), so the join ends.
//!
//! A panic inside a closure is caught and becomes [`Panicked`] for the one who waits. (The
//! shipped EXE is built with `panic = "abort"`: there a panic ends the process on whatever
//! thread it happens, as it does without threads.)
//!
//! Threads are started one by one as work comes in, so `-@ 64` on a file of three blocks
//! starts three.
use std::cell::Cell;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;

/// The most threads a pool starts, whatever `-@` says. C starts as many as asked for and
/// fails ("Error creating thread pool") when the system refuses; more threads than this
/// only cost memory.
pub const MAX_THREADS: usize = 128;

/// The closure behind a ticket panicked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Panicked;

/// A lock whose holder panicked still guards consistent data here (no closure runs under
/// one), so the poison mark is ignored.
fn lock<T: ?Sized>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

type Job<T> = Box<dyn FnOnce() -> T + Send>;

enum State<T> {
    Queued(Job<T>),
    Running,
    Done(T),
    Panicked,
    /// Withdrawn, or the result was taken.
    Gone,
}

struct Slot<T> {
    state: Mutex<State<T>>,
    done: Condvar,
}

impl<T> Slot<T> {
    /// The closure, if nobody has begun it.
    fn begin(&self) -> Option<Job<T>> {
        let mut g = lock(&self.state);
        if matches!(*g, State::Queued(_))
            && let State::Queued(f) = std::mem::replace(&mut *g, State::Running)
        {
            return Some(f);
        }
        None
    }
}

trait Task: Send + Sync {
    fn run(&self);
}

impl<T: Send> Task for Slot<T> {
    fn run(&self) {
        let Some(f) = self.begin() else {
            return;
        };
        let r = catch_unwind(AssertUnwindSafe(f));
        *lock(&self.state) = match r {
            Ok(v) => State::Done(v),
            Err(_) => State::Panicked,
        };
        self.done.notify_all();
    }
}

struct Queue {
    jobs: VecDeque<Arc<dyn Task>>,
    /// Those that go first: what the caller's thread needs to go on.
    input: VecDeque<Arc<dyn Task>>,
    /// Workers waiting for a job.
    idle: usize,
    /// How many threads may run (lowered to what the system allowed when it refuses one).
    limit: usize,
    threads: Vec<JoinHandle<()>>,
    stop: bool,
}

struct Shared {
    q: Mutex<Queue>,
    more: Condvar,
    /// There are processors enough for the workers and one more.
    room: bool,
}

thread_local! {
    /// This thread is a worker, or does a worker's job while it waits.
    static AT_WORK: Cell<bool> = const { Cell::new(false) };
}

impl Shared {
    /// Does the next job on this thread, which has to wait for a worker: with few threads
    /// the one that waits is as good as another worker. False when there is none, or on a
    /// thread that is at work already (jobs do not pile up on its stack), or when the
    /// workers need every processor: then it only comes late to its own work (view, sort
    /// and CRAM writing with `-@ 4` on 4 processors took 3 to 9 % longer).
    fn help(&self) -> bool {
        if !self.room || AT_WORK.get() {
            return false;
        }
        let t = {
            let mut g = lock(&self.q);
            g.input.pop_front().or_else(|| g.jobs.pop_front())
        };
        let Some(t) = t else {
            return false;
        };
        AT_WORK.set(true);
        t.run();
        AT_WORK.set(false);
        true
    }
}

fn worker(s: &Shared) {
    AT_WORK.set(true);
    let mut g = lock(&s.q);
    loop {
        if g.stop {
            return;
        }
        if let Some(t) = g.input.pop_front().or_else(|| g.jobs.pop_front()) {
            drop(g);
            t.run();
            // the ticket's closure and result are released outside the lock
            drop(t);
            g = lock(&s.q);
        } else {
            g.idle += 1;
            g = s.more.wait(g).unwrap_or_else(PoisonError::into_inner);
            g.idle -= 1;
        }
    }
}

struct Inner {
    shared: Arc<Shared>,
    threads: usize,
    /// One thread more that reads and writes files, and computes nothing, when there are
    /// processors enough. (htslib has one for each file: `bgzf_mt_reader`,
    /// `sam_dispatcher_write`.)
    files_thread: Option<Pool>,
    /// The readers and the writers at work on this pool.
    files: [AtomicUsize; 2],
    /// What the readers have in flight beyond their shares ([`Seat::ask_for_more`]).
    lent: AtomicUsize,
}

/// A file's place at a pool. What it may have in flight is its share of the whole: a merge
/// of a thousand files would hold a thousand times as much otherwise.
pub(crate) struct Seat {
    pub(crate) pool: Pool,
    side: usize,
    extra: usize,
}

impl Seat {
    pub(crate) fn reader(pool: &Pool) -> Self {
        Self::new(pool, 0)
    }
    pub(crate) fn writer(pool: &Pool) -> Self {
        Self::new(pool, 1)
    }
    fn new(pool: &Pool, side: usize) -> Self {
        pool.0.files[side].fetch_add(1, Ordering::Relaxed);
        Self {
            pool: pool.clone(),
            side,
            extra: 0,
        }
    }

    /// More than the [`Seat::share`] for a file whose next piece was not ready when it was
    /// wanted: after a large sort, most records come from one or two of its many temporary
    /// files, and two blocks ahead of them leave the workers idle. What there is to give is
    /// four times what a single file has, for all files together, so it stays bounded.
    pub(crate) fn ask_for_more(&mut self, part: usize) {
        let all = 4 * (2 * self.pool.threads() + 1) * part;
        let more = self.extra.max(part);
        let lent = &self.pool.0.lent;
        if lent.fetch_add(more, Ordering::Relaxed) + more <= all {
            self.extra += more;
        } else {
            lent.fetch_sub(more, Ordering::Relaxed);
        }
    }

    /// What [`Seat::ask_for_more`] was given so far.
    pub(crate) fn extra(&self) -> usize {
        self.extra
    }

    /// The files on this file's side.
    pub(crate) fn files(&self) -> usize {
        self.pool.0.files[self.side].load(Ordering::Relaxed).max(1)
    }

    /// This file's share: one part for itself and two for each worker, divided by the
    /// files on its side.
    pub(crate) fn share(&self, part: usize) -> usize {
        let files = self.files();
        ((2 * self.pool.threads() + 1) * part / files).max(2)
    }
}

impl Drop for Seat {
    fn drop(&mut self) {
        self.pool.0.files[self.side].fetch_sub(1, Ordering::Relaxed);
        self.pool.0.lent.fetch_sub(self.extra, Ordering::Relaxed);
    }
}

impl Drop for Inner {
    fn drop(&mut self) {
        let threads = {
            let mut g = lock(&self.shared.q);
            g.stop = true;
            g.jobs.clear();
            g.input.clear();
            std::mem::take(&mut g.threads)
        };
        self.shared.more.notify_all();
        let me = std::thread::current().id();
        for t in threads {
            // a closure that owned the last clone ends the pool on a worker: that one sees
            // `stop` when it returns
            if t.thread().id() != me {
                let _ = t.join();
            }
        }
    }
}

/// Worker threads shared by the input and the output of a command (`hts_tpool`).
#[derive(Clone)]
pub struct Pool(Arc<Inner>);

impl std::fmt::Debug for Pool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Pool")
            .field("threads", &self.0.threads)
            .finish_non_exhaustive()
    }
}

impl Pool {
    /// The pool of `-@ n`: `None` for 0 and below, as every command of samtools takes it
    /// (`if (ga.nthreads > 0)`).
    pub fn new(n: i32) -> Option<Self> {
        let n = usize::try_from(n).ok().filter(|&n| n > 0)?;
        let threads = n.min(MAX_THREADS);
        let processors = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
        let files_thread = (processors > threads + 1).then(|| Self::with(1, false, None));
        Some(Self::with(threads, processors > threads, files_thread))
    }

    fn with(threads: usize, room: bool, files_thread: Option<Self>) -> Self {
        Self(Arc::new(Inner {
            shared: Arc::new(Shared {
                q: Mutex::new(Queue {
                    jobs: VecDeque::new(),
                    input: VecDeque::new(),
                    idle: 0,
                    limit: threads,
                    threads: Vec::new(),
                    stop: false,
                }),
                more: Condvar::new(),
                room,
            }),
            threads,
            files_thread,
            files: [AtomicUsize::new(0), AtomicUsize::new(0)],
            lent: AtomicUsize::new(0),
        }))
    }

    /// The number of threads asked for (at most [`MAX_THREADS`]).
    pub fn threads(&self) -> usize {
        self.0.threads
    }

    /// Hand `f` to the workers.
    pub fn submit<T, F>(&self, f: F) -> Ticket<T>
    where
        T: Send + 'static,
        F: FnOnce() -> T + Send + 'static,
    {
        self.submit_to(f, false)
    }

    /// Hand `f` to the workers, to be done before all that [`Pool::submit`] has given them:
    /// a piece of the input, without which there will soon be nothing to do.
    pub(crate) fn submit_input<T, F>(&self, f: F) -> Ticket<T>
    where
        T: Send + 'static,
        F: FnOnce() -> T + Send + 'static,
    {
        self.submit_to(f, true)
    }

    /// The same for a closure that reads or writes a file on disk and does little else.
    pub(crate) fn submit_file<T, F>(&self, f: F) -> Ticket<T>
    where
        T: Send + 'static,
        F: FnOnce() -> T + Send + 'static,
    {
        match &self.0.files_thread {
            Some(p) => p.submit(f),
            None => self.submit_input(f),
        }
    }

    fn submit_to<T, F>(&self, f: F, input: bool) -> Ticket<T>
    where
        T: Send + 'static,
        F: FnOnce() -> T + Send + 'static,
    {
        let slot = Arc::new(Slot {
            state: Mutex::new(State::Queued(Box::new(f))),
            done: Condvar::new(),
        });
        let s = &self.0.shared;
        let mut g = lock(&s.q);
        let t = Arc::clone(&slot) as Arc<dyn Task>;
        if input {
            g.input.push_back(t);
        } else {
            g.jobs.push_back(t);
        }
        // a worker that was woken and has not come round yet still counts as idle, and so
        // does the job it was woken for
        if g.jobs.len() + g.input.len() > g.idle && g.threads.len() < g.limit {
            let sh = Arc::clone(s);
            match std::thread::Builder::new().spawn(move || worker(&sh)) {
                Ok(t) => g.threads.push(t),
                // go on with those there are; with none, the waiting side does the work
                Err(_) => g.limit = g.threads.len(),
            }
        }
        let wake = g.idle > 0;
        drop(g);
        if wake {
            s.more.notify_one();
        }
        Ticket {
            slot,
            pool: Arc::clone(s),
        }
    }
}

/// Runs `f` on every item, on up to `threads` threads (this one among them), and returns
/// when all are done. For work on borrowed data, such as the blocks of `sort`; a panic in
/// `f` is passed on.
pub fn for_each<T: Send>(threads: usize, items: Vec<T>, f: impl Fn(T) + Sync) {
    let more = threads.min(MAX_THREADS).min(items.len()).saturating_sub(1);
    let items = Mutex::new(items.into_iter());
    let work = || {
        loop {
            let next = lock(&items).next();
            let Some(x) = next else {
                break;
            };
            f(x);
        }
    };
    std::thread::scope(|s| {
        for _ in 0..more {
            if std::thread::Builder::new().spawn_scoped(s, work).is_err() {
                break; // those there are do it
            }
        }
        work();
    });
}

/// A claim on the result of one closure.
pub struct Ticket<T> {
    slot: Arc<Slot<T>>,
    pool: Arc<Shared>,
}

impl<T> std::fmt::Debug for Ticket<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Ticket").finish_non_exhaustive()
    }
}

impl<T> Ticket<T> {
    /// The result, computed here if no worker has begun it.
    pub fn wait(self) -> Result<T, Panicked> {
        if let Some(f) = self.slot.begin() {
            return catch_unwind(AssertUnwindSafe(f)).map_err(|_| Panicked);
        }
        let mut g = lock(&self.slot.state);
        loop {
            match std::mem::replace(&mut *g, State::Gone) {
                State::Done(v) => return Ok(v),
                State::Panicked | State::Gone => return Err(Panicked),
                s @ (State::Running | State::Queued(_)) => *g = s,
            }
            drop(g);
            let helped = self.pool.help();
            g = lock(&self.slot.state);
            if helped || !matches!(*g, State::Running) {
                continue;
            }
            g = self
                .slot
                .done
                .wait(g)
                .unwrap_or_else(PoisonError::into_inner);
        }
    }

    /// Would [`Ticket::wait`] return at once?
    pub fn is_ready(&self) -> bool {
        matches!(
            *lock(&self.slot.state),
            State::Done(_) | State::Panicked | State::Gone
        )
    }
}

impl<T> Drop for Ticket<T> {
    fn drop(&mut self) {
        // withdraw what no worker has begun (a running one finds nobody interested)
        let f = self.slot.begin();
        if f.is_some() {
            *lock(&self.slot.state) = State::Gone;
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::time::Duration;

    /// Runs `f` on a thread of its own and fails the test when it is not done in time: a
    /// hang must be a failure, not a test run that never ends.
    pub(crate) fn in_time<T: Send + 'static>(
        secs: u64,
        f: impl FnOnce() -> T + Send + 'static,
    ) -> T {
        let (tx, rx) = std::sync::mpsc::channel();
        let t = std::thread::spawn(move || {
            let v = f();
            let _ = tx.send(());
            v
        });
        match rx.recv_timeout(Duration::from_secs(secs)) {
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("hangs"),
            _ => match t.join() {
                Ok(v) => v,
                Err(e) => std::panic::resume_unwind(e),
            },
        }
    }

    fn pool(n: i32) -> Pool {
        Pool::new(n).expect("a pool")
    }

    #[test]
    fn no_pool_for_zero_and_below_and_a_bound_above() {
        assert!(Pool::new(0).is_none());
        assert!(Pool::new(-3).is_none());
        assert!(Pool::new(i32::MIN).is_none());
        assert_eq!(pool(1).threads(), 1);
        assert_eq!(pool(i32::MAX).threads(), MAX_THREADS);
    }

    #[test]
    fn results_come_back_in_the_order_of_the_tickets() {
        in_time(60, || {
            for n in [1, 2, 8] {
                let p = pool(n);
                // the first ones take longest
                let t: Vec<_> = (0..200u64)
                    .map(|i| {
                        p.submit(move || {
                            std::thread::sleep(Duration::from_micros(200 - i));
                            i
                        })
                    })
                    .collect();
                let got: Vec<u64> = t.into_iter().map(|t| t.wait().expect("runs")).collect();
                assert_eq!(got, (0..200).collect::<Vec<_>>());
            }
        });
    }

    #[test]
    fn many_small_jobs_and_one_slow_one() {
        in_time(120, || {
            let p = pool(4);
            let slow = p.submit(|| {
                std::thread::sleep(Duration::from_millis(300));
                7
            });
            let ran = Arc::new(AtomicUsize::new(0));
            let mut q = VecDeque::new();
            for i in 0..50_000usize {
                let r = Arc::clone(&ran);
                q.push_back(p.submit(move || {
                    r.fetch_add(1, Ordering::Relaxed);
                    i
                }));
                if q.len() == 16 {
                    let t = q.pop_front().expect("16");
                    assert_eq!(t.wait(), Ok(i - 15));
                }
            }
            for (k, t) in q.into_iter().enumerate() {
                assert_eq!(t.wait(), Ok(50_000 - 15 + k));
            }
            // every job ran once
            assert_eq!(ran.load(Ordering::Relaxed), 50_000);
            assert_eq!(slow.wait(), Ok(7));
        });
    }

    #[test]
    fn a_panic_is_an_error_of_that_ticket_only() {
        in_time(60, || {
            let p = pool(2);
            let t: Vec<_> = (0..20)
                .map(|i| {
                    p.submit(move || {
                        assert!(i % 5 != 3, "a job that panics (expected in this test)");
                        i
                    })
                })
                .collect();
            std::thread::sleep(Duration::from_millis(20));
            for (i, t) in t.into_iter().enumerate() {
                let want = if i % 5 == 3 { Err(Panicked) } else { Ok(i) };
                assert_eq!(t.wait(), want);
            }
            // and the pool still works
            assert_eq!(p.submit(|| 5).wait(), Ok(5));
        });
    }

    #[test]
    fn dropped_tickets_are_withdrawn_and_the_pool_joins_its_threads() {
        in_time(60, || {
            let ran = Arc::new(AtomicUsize::new(0));
            let alive = Arc::new(());
            let p = pool(3);
            let mut t = Vec::new();
            for _ in 0..1000 {
                let (r, a) = (Arc::clone(&ran), Arc::clone(&alive));
                t.push(p.submit(move || {
                    std::thread::sleep(Duration::from_millis(1));
                    r.fetch_add(1, Ordering::Relaxed);
                    drop(a);
                }));
            }
            drop(t);
            // the withdrawn closures are gone at once, whether or not a worker comes by
            assert!(Arc::strong_count(&alive) <= 1 + 3);
            drop(p);
            assert_eq!(Arc::strong_count(&alive), 1);
            assert!(ran.load(Ordering::Relaxed) < 1000);
        });
    }

    #[test]
    fn work_is_done_without_a_free_worker() {
        in_time(60, || {
            // the only worker waits for a job that is queued behind it
            let p = pool(1);
            let q = p.clone();
            let (tx, rx) = std::sync::mpsc::channel::<()>();
            let outer = p.submit(move || {
                rx.recv().expect("go");
                let inner = q.submit(|| 40);
                inner.wait().expect("inner") + 2
            });
            // more jobs in front of the inner one
            let rest: Vec<_> = (0..5).map(|i| p.submit(move || i)).collect();
            tx.send(()).expect("send");
            for (i, t) in rest.into_iter().enumerate() {
                assert_eq!(t.wait(), Ok(i));
            }
            // (the closure owned a clone of the pool: it is released before the result)
            assert_eq!(outer.wait(), Ok(42));
        });
    }

    /// Who waits for a worker does the jobs behind it meanwhile, if there is a processor
    /// for it, and not otherwise.
    #[test]
    fn the_one_who_waits_helps() {
        in_time(60, || {
            let here = std::thread::current().id();
            for room in [true, false] {
                let mut p = pool(1);
                let shared = Arc::get_mut(&mut p.0).and_then(|i| Arc::get_mut(&mut i.shared));
                shared.expect("no worker yet").room = room;
                let (begun, has_begun) = std::sync::mpsc::channel();
                let (tx, rx) = std::sync::mpsc::channel();
                // the only worker is held up until the job behind has run, or for a while
                let first = p.submit(move || {
                    begun.send(()).expect("send");
                    rx.recv_timeout(Duration::from_millis(if room { 50_000 } else { 200 }))
                        .is_ok()
                });
                has_begun.recv().expect("begun");
                let second = p.submit(move || {
                    tx.send(()).ok();
                    std::thread::current().id()
                });
                assert_eq!(first.wait(), Ok(room));
                if room {
                    assert_eq!(second.wait(), Ok(here));
                }
                assert!(!AT_WORK.get());
            }
        });
    }

    #[test]
    fn pools_come_and_go() {
        in_time(120, || {
            for i in 0..300 {
                let p = pool(1 + i % 9);
                let t: Vec<_> = (0..i % 7).map(|k| p.submit(move || k)).collect();
                if i % 2 == 0 {
                    drop(p);
                    // what was queued is still there for the one who waits
                    for (k, t) in t.into_iter().enumerate() {
                        assert_eq!(t.wait(), Ok(k as i32));
                    }
                }
            }
        });
    }
}
