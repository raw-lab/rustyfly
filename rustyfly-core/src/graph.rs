//! Assembly (string / overlap) graph construction and simplification.
//!
//! Each read contributes two oriented vertices (forward / reverse). Dovetail
//! overlaps become directed arcs whose *length* is the exact offset of the
//! successor's start inside the predecessor, measured from a shared k-mer
//! anchor, so a unitig's sequence is the concatenation of read prefixes with no
//! duplicated or missing bases at the junctions. The graph is simplified with
//! the classic recipe (contained-read removal, Myers transitive reduction, tip
//! cutting, bubble popping, short-overlap pruning at branches, internal-read
//! cutting) and contracted into unitigs; a unitig whose walk returns to its
//! first read is emitted as a closed circular contig.

use crate::config::Params;
use crate::overlap::Overlap;
use crate::seq::revcomp;
use crate::store::ReadStore;

/// Vertex id: `read_index * 2 + orientation` (0 = forward, 1 = reverse).
pub type Vid = u32;

#[inline]
pub(crate) fn vid(read: u32, fwd: bool) -> Vid {
    read * 2 + if fwd { 0 } else { 1 }
}
#[inline]
pub(crate) fn flip(v: Vid) -> Vid {
    v ^ 1
}
#[inline]
pub(crate) fn read_of(v: Vid) -> u32 {
    v >> 1
}
#[inline]
pub(crate) fn is_fwd(v: Vid) -> bool {
    v & 1 == 0
}

/// A finished contig / unitig.
#[derive(Clone, Debug)]
pub struct Contig {
    /// Stable 1-based name, e.g. `contig_1`.
    pub name: String,
    /// Assembled sequence (uppercase ACGTN).
    pub seq: Vec<u8>,
    /// Reads assigned to this contig (layout reads, replaced by all placed
    /// reads after polishing).
    pub reads: Vec<u32>,
    /// Whether the contig closes into a circle.
    pub circular: bool,
    /// Estimated read coverage.
    pub coverage: f64,
    /// Estimated copy number / multiplicity.
    pub multiplicity: u32,
    /// Whether the contig is flagged as a collapsed repeat.
    pub is_repeat: bool,
    /// Oriented vertex path through the read graph.
    pub path: Vec<Vid>,
}

/// A link between two contigs in the assembly graph (for GFA).
#[derive(Clone, Debug)]
pub struct Link {
    pub from: usize,
    pub from_fwd: bool,
    pub to: usize,
    pub to_fwd: bool,
    pub overlap: u32,
}

/// The simplified assembly: contigs plus their connectivity.
pub struct Assembly {
    pub contigs: Vec<Contig>,
    pub links: Vec<Link>,
    /// Duplicated haplotype contigs moved out of the primary assembly.
    pub alt: Vec<Contig>,
}

/// Directed arc `v -> w`: `w` starts `len` bases into `v`; they share `ol` bases.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Arc {
    pub v: Vid,
    pub w: Vid,
    pub len: u32,
    pub ol: u32,
    pub del: bool,
}

/// Oriented-read string graph.
pub(crate) struct StringGraph {
    /// Optional directory for per-stage debug snapshots.
    pub debug_dir: Option<String>,
    /// Read names (debug output only).
    pub names: Vec<String>,
    /// For contained reads, one read that contains them.
    pub contained_by: Vec<u32>,
    pub read_len: Vec<u32>,
    /// Reads removed from the graph (contained, tips, bubbles).
    pub read_del: Vec<bool>,
    /// Arcs sorted by `(v, len)`.
    pub arcs: Vec<Arc>,
    /// Per vertex: start offset into `arcs` (length `n_vtx + 1`).
    idx: Vec<usize>,
}

/// End type of a unitig walk (miniasm nomenclature).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum End {
    Mergeable,
    Tip,
    MultiOut,
    MultiNei,
}

#[derive(Clone, Copy, Default)]
struct BubInfo {
    s: bool,
    c: u32,
    d: u32,
    dmax: u32,
    p: Vid,
    r: u32,
}

impl StringGraph {
    /// Build the graph from overlaps: mark contained reads, then add every
    /// dovetail between two non-contained reads as an arc pair (arc +
    /// reverse-complement twin). Arcs are only materialised for reads that
    /// stay in the graph, so deep data (most reads contained) stays small.
    pub fn from_overlaps(
        read_len: Vec<u32>,
        overlaps: &[Overlap],
        extra_contained: &[(u32, u32)],
    ) -> Self {
        let n = read_len.len();
        let mut contained = vec![false; n];
        let mut contained_by = vec![u32::MAX; n];
        for &(inner, outer) in extra_contained {
            contained[inner as usize] = true;
            contained_by[inner as usize] = outer;
        }
        let containment = crate::overlap::containment;
        for o in overlaps {
            if let Some((inner, outer)) = containment(o) {
                contained[inner as usize] = true;
                contained_by[inner as usize] = outer;
            }
        }
        let n_arcs = overlaps
            .iter()
            .filter(|o| !contained[o.q as usize] && !contained[o.t as usize])
            .count();
        let mut arcs: Vec<Arc> = Vec::with_capacity(n_arcs * 2);
        for o in overlaps {
            if contained[o.q as usize] || contained[o.t as usize] || containment(o).is_some() {
                continue;
            }
            let (ql, tl) = (o.q_len, o.t_len);
            let (qs, ts) = (o.q_start, o.t_start);
            let tv = vid(o.t, !o.rev);
            let (fq, ft) = (o.first.0 as i64, o.first.1 as i64);
            let (lq, lt) = (o.last.0 as i64, o.last.1 as i64);
            let (qli, tli) = (ql as i64, tl as i64);
            if qs > ts {
                // q precedes t.
                let l1 = fq - ft;
                let l2 = tli - qli + lq - lt;
                if l1 > 0 && l1 < qli && l2 > 0 && l2 < tli {
                    arcs.push(Arc {
                        v: vid(o.q, true),
                        w: tv,
                        len: l1 as u32,
                        ol: (qli - l1) as u32,
                        del: false,
                    });
                    arcs.push(Arc {
                        v: flip(tv),
                        w: vid(o.q, false),
                        len: l2 as u32,
                        ol: (tli - l2) as u32,
                        del: false,
                    });
                }
            } else {
                // t precedes q.
                let l1 = ft - fq;
                let l2 = qli - tli + lt - lq;
                if l1 > 0 && l1 < tli && l2 > 0 && l2 < qli {
                    arcs.push(Arc {
                        v: tv,
                        w: vid(o.q, true),
                        len: l1 as u32,
                        ol: (tli - l1) as u32,
                        del: false,
                    });
                    arcs.push(Arc {
                        v: vid(o.q, false),
                        w: flip(tv),
                        len: l2 as u32,
                        ol: (qli - l2) as u32,
                        del: false,
                    });
                }
            }
        }
        let mut g = StringGraph {
            debug_dir: None,
            names: Vec::new(),
            contained_by,
            read_len,
            read_del: contained,
            arcs,
            idx: Vec::new(),
        };
        g.cleanup();
        g
    }

    /// Enable per-stage snapshots into `dir` (read names are only kept then).
    pub fn enable_debug(&mut self, dir: String, store: &ReadStore) {
        self.names = (0..store.len())
            .map(|i| store.name(i).to_string())
            .collect();
        self.debug_dir = Some(dir);
    }

    /// Write live arcs and deleted reads to `<debug_dir>/<tag>.tsv`.
    pub fn snapshot(&self, tag: &str) {
        if std::env::var_os("RUSTYFLY_STAGE_RSS").is_some() {
            let (cur, peak) = crate::sys::rss();
            eprintln!(
                "STAGE {tag}: rss {} MB peak {} MB arcs {}",
                cur >> 20,
                peak >> 20,
                self.arcs.len()
            );
        }
        let dir = match &self.debug_dir {
            Some(d) => d,
            None => return,
        };
        let _ = std::fs::create_dir_all(dir);
        let mut s = String::new();
        for a in &self.arcs {
            if a.del {
                continue;
            }
            s.push_str(&format!(
                "A\t{}\t{}\t{}\t{}\t{}\t{}\n",
                self.names[read_of(a.v) as usize],
                if is_fwd(a.v) { '+' } else { '-' },
                self.names[read_of(a.w) as usize],
                if is_fwd(a.w) { '+' } else { '-' },
                a.len,
                a.ol
            ));
        }
        for (r, &d) in self.read_del.iter().enumerate() {
            if d {
                let by = self.contained_by[r];
                s.push_str(&format!(
                    "D\t{}\t{}\n",
                    self.names[r],
                    if by == u32::MAX {
                        "-".to_string()
                    } else {
                        self.names[by as usize].clone()
                    }
                ));
            }
        }
        let _ = std::fs::write(format!("{dir}/{tag}.tsv"), s);
    }

    #[inline]
    fn n_vtx(&self) -> usize {
        self.read_len.len() * 2
    }

    /// Arc index range of a vertex.
    #[inline]
    fn range(&self, v: Vid) -> std::ops::Range<usize> {
        self.idx[v as usize]..self.idx[v as usize + 1]
    }

    /// Live out-arcs of `v`.
    pub fn out(&self, v: Vid) -> impl Iterator<Item = &Arc> {
        self.arcs[self.range(v)].iter().filter(|a| !a.del)
    }

    /// Number of live out-arcs.
    #[inline]
    pub fn out_n(&self, v: Vid) -> usize {
        self.out(v).count()
    }

    /// Number of live in-arcs (via the reverse-complement twin relation).
    #[inline]
    pub fn in_n(&self, v: Vid) -> usize {
        self.out_n(flip(v))
    }

    /// Drop deleted arcs and arcs touching deleted reads; dedupe parallel arcs
    /// (keeping the longest overlap); re-sort and re-index.
    pub fn cleanup(&mut self) {
        let del = &self.read_del;
        self.arcs
            .retain(|a| !a.del && !del[read_of(a.v) as usize] && !del[read_of(a.w) as usize]);
        // Dedupe (v, w): keep the arc with the largest overlap.
        self.arcs
            .sort_unstable_by(|a, b| a.v.cmp(&b.v).then(a.w.cmp(&b.w)).then(b.ol.cmp(&a.ol)));
        self.arcs.dedup_by(|a, b| a.v == b.v && a.w == b.w);
        self.arcs
            .sort_unstable_by(|a, b| a.v.cmp(&b.v).then(a.len.cmp(&b.len)).then(a.w.cmp(&b.w)));
        let nv = self.n_vtx();
        let mut idx = vec![0usize; nv + 1];
        for a in &self.arcs {
            idx[a.v as usize + 1] += 1;
        }
        for i in 0..nv {
            idx[i + 1] += idx[i];
        }
        self.idx = idx;
    }

    /// Delete any arc whose reverse-complement twin is missing or deleted.
    pub fn symm(&mut self) -> usize {
        let mut kill = Vec::new();
        for i in 0..self.arcs.len() {
            let a = self.arcs[i];
            if a.del {
                continue;
            }
            let tv = flip(a.w);
            let want = flip(a.v);
            let ok = self.arcs[self.range(tv)]
                .iter()
                .any(|b| !b.del && b.w == want);
            if !ok {
                kill.push(i);
            }
        }
        for &i in &kill {
            self.arcs[i].del = true;
        }
        kill.len()
    }

    /// Set the deleted flag of arc `i` and of its reverse-complement twin.
    fn set_arc_pair(&mut self, i: usize, del: bool) {
        let a = self.arcs[i];
        self.arcs[i].del = del;
        let (tv, tw) = (flip(a.w), flip(a.v));
        for j in self.range(tv) {
            if self.arcs[j].w == tw {
                self.arcs[j].del = del;
            }
        }
    }

    /// Mark a read (both orientations, all arcs) deleted.
    fn del_read(&mut self, r: u32) {
        self.read_del[r as usize] = true;
        for v in [vid(r, true), vid(r, false)] {
            for i in self.range(v) {
                self.arcs[i].del = true;
            }
            // In-arcs of v are the twins of out-arcs of flip(v): delete them too.
            let fv = flip(v);
            let targets: Vec<Vid> = self.arcs[self.range(fv)].iter().map(|a| a.w).collect();
            for t in targets {
                let src = flip(t);
                for i in self.range(src) {
                    if self.arcs[i].w == v {
                        self.arcs[i].del = true;
                    }
                }
            }
        }
    }

    /// Myers (2005) transitive reduction with indel fuzz.
    pub fn transitive_reduction(&mut self, fuzz: u32) -> usize {
        const VACANT: u8 = 0;
        const INPLAY: u8 = 1;
        const ELIMINATED: u8 = 2;
        let nv = self.n_vtx();
        let mut mark = vec![VACANT; nv];
        let mut reduce = vec![false; self.arcs.len()];
        for v in 0..nv as Vid {
            let rv = self.range(v);
            if rv.is_empty() {
                continue;
            }
            let live: Vec<usize> = rv.clone().filter(|&i| !self.arcs[i].del).collect();
            if live.is_empty() {
                continue;
            }
            for &i in &live {
                mark[self.arcs[i].w as usize] = INPLAY;
            }
            let longest = self.arcs[*live.last().unwrap()].len + fuzz;
            for &i in &live {
                let a = self.arcs[i];
                if mark[a.w as usize] != INPLAY {
                    continue;
                }
                for j in self.range(a.w) {
                    let b = self.arcs[j];
                    if b.del {
                        continue;
                    }
                    if a.len + b.len > longest {
                        break;
                    }
                    if mark[b.w as usize] != VACANT {
                        mark[b.w as usize] = ELIMINATED;
                    }
                }
            }
            for &i in &live {
                let w = self.arcs[i].w as usize;
                if mark[w] == ELIMINATED {
                    reduce[i] = true;
                }
                mark[w] = VACANT;
            }
        }
        let mut n = 0;
        for (i, r) in reduce.into_iter().enumerate() {
            if r {
                self.arcs[i].del = true;
                n += 1;
            }
        }
        if n > 0 {
            self.symm();
            self.cleanup();
        }
        n
    }

    /// Classify the far side of `v`: is there exactly one successor which has
    /// exactly one predecessor?
    fn next_end(&self, v: Vid) -> (End, Vid) {
        let mut it = self.out(v);
        let first = match it.next() {
            None => return (End::Tip, 0),
            Some(a) => a.w,
        };
        if it.next().is_some() {
            return (End::MultiOut, 0);
        }
        if self.in_n(first) != 1 {
            return (End::MultiNei, first);
        }
        (End::Mergeable, first)
    }

    /// Walk forward from `v` along unambiguous arcs for at most `max_ext` steps.
    fn extend(&self, v: Vid, max_ext: usize, path: &mut Vec<Vid>) -> End {
        path.clear();
        path.push(v);
        let mut cur = v;
        let mut left = max_ext;
        loop {
            let (end, w) = self.next_end(cur);
            if end != End::Mergeable {
                return end;
            }
            if w == v {
                return End::Mergeable; // closed loop: not a tip
            }
            path.push(w);
            cur = w;
            left = left.saturating_sub(1);
            if left == 0 {
                return End::Mergeable;
            }
        }
    }

    /// How far back (bases from its first read to `u`) the branch entering
    /// `u` from predecessor `p` reaches before it dead-ends, or `None` if it
    /// is not a short dead-end branch (it runs on past `max_ext` reads or
    /// into a branching vertex).
    fn branch_reach(&self, p: Vid, u: Vid, max_ext: usize) -> Option<u64> {
        let mut d = self.arc(p, u)?.len as u64;
        let mut cur = p;
        for _ in 0..max_ext {
            let mut preds = self.out(flip(cur)).map(|a| flip(a.w));
            let q = match (preds.next(), preds.next()) {
                (None, _) => return Some(d),
                (Some(q), None) => q,
                _ => return None,
            };
            if self.out_n(q) != 1 {
                return None;
            }
            d += self.arc(q, cur)?.len as u64;
            cur = q;
        }
        None
    }

    /// Is the dead-end `path` (first read without predecessors) outreached
    /// where it joins the graph? Another branch into the junction must run
    /// on into the graph, or dead-end further back. At the true end of a
    /// linear molecule every branch is such a short dead end (reads ending
    /// at staggered positions); the one reaching furthest is kept, so
    /// repeated tip cutting does not erode the end.
    fn outreached(&self, path: &[Vid], max_ext: usize) -> bool {
        let x = *path.last().unwrap();
        let mut reach = 0u64;
        for pair in path.windows(2) {
            reach += self.arc(pair[0], pair[1]).map_or(0, |a| a.len as u64);
        }
        self.out(x).any(|a| {
            let (u, tr) = (a.w, reach + a.len as u64);
            self.out(flip(u)).map(|b| flip(b.w)).any(|p| {
                p != x
                    && match self.branch_reach(p, u, max_ext) {
                        None => true,
                        Some(r) => r > tr || (r == tr && p < path[0]),
                    }
            })
        })
    }

    /// Remove short dead-end paths (at most `max_ext` reads): isolated
    /// fragments, and branches outreached where they join the graph.
    pub fn cut_tips(&mut self, max_ext: usize) -> usize {
        let mut cnt = 0;
        let mut path = Vec::new();
        for v in 0..self.n_vtx() as Vid {
            if self.read_del[read_of(v) as usize] {
                continue;
            }
            if self.in_n(v) != 0 {
                continue;
            }
            match self.extend(v, max_ext, &mut path) {
                End::Mergeable => continue,
                End::Tip => {}
                End::MultiOut | End::MultiNei => {
                    if !self.outreached(&path, max_ext) {
                        continue;
                    }
                }
            }
            for &x in &path.clone() {
                self.del_read(read_of(x));
            }
            cnt += 1;
        }
        if cnt > 0 {
            self.cleanup();
        }
        cnt
    }

    /// Remove short unitigs bridging two branching vertices (repeat-induced
    /// false joins).
    pub fn cut_internal(&mut self, max_ext: usize) -> usize {
        let mut cnt = 0;
        let mut path = Vec::new();
        for v in 0..self.n_vtx() as Vid {
            if self.read_del[read_of(v) as usize] {
                continue;
            }
            // v's predecessor side must be a branching neighbour.
            let (end_in, _) = self.next_end(flip(v));
            if end_in != End::MultiNei {
                continue;
            }
            if self.extend(v, max_ext, &mut path) != End::MultiNei {
                continue;
            }
            for &x in &path.clone() {
                self.del_read(read_of(x));
            }
            cnt += 1;
        }
        if cnt > 0 {
            self.cleanup();
        }
        cnt
    }

    /// Vertices reachable from `v` within `max_dist` bases (at most `cap` of
    /// them), with the shortest distance found, starting at offset `d0`.
    fn reach(&self, v: Vid, d0: u32, max_dist: u32, cap: usize) -> Vec<(Vid, u32)> {
        let mut seen: Vec<(Vid, u32)> = vec![(v, d0)];
        let mut i = 0;
        while i < seen.len() && seen.len() < cap {
            let (x, d) = seen[i];
            i += 1;
            for a in self.out(x) {
                let nd = d + a.len;
                if nd > max_dist {
                    continue;
                }
                match seen.iter_mut().find(|s| s.0 == a.w) {
                    Some(s) => s.1 = s.1.min(nd),
                    None => seen.push((a.w, nd)),
                }
            }
        }
        seen
    }

    /// Do the arcs `v -> best` and `v -> alt` open the two branches of a
    /// bubble? True when `alt` cannot be reached from `best` (so `v -> alt`
    /// is not a transitive shortcut) but both branches meet again within
    /// `max_dist` at about the same distance from `v` — the signature of a
    /// heterozygous indel or structural variant, where reads of the two
    /// haplotypes stop overlapping across the variant.
    fn opens_bubble(&self, best: &Arc, alt: &Arc, max_dist: u32) -> bool {
        const CAP: usize = 96;
        let ra = self.reach(best.w, best.len, max_dist, CAP);
        // A transitive shortcut, or a cycle back through the fork (circular
        // molecules, tandem arrays): not a bubble.
        if ra.iter().any(|s| s.0 == alt.w || s.0 == best.v) {
            return false;
        }
        let rb = self.reach(alt.w, alt.len, max_dist, CAP);
        if rb.iter().any(|s| s.0 == best.v) {
            return false;
        }
        rb.iter().skip(1).any(|&(u, db)| {
            ra.iter().any(|&(x, da)| {
                if x != u {
                    return false;
                }
                let (lo, hi) = (da.min(db), da.max(db));
                hi - lo <= (hi / 10 + 1000).max(12_000)
            })
        })
    }

    /// At branching vertices drop arcs whose overlap is much shorter than the
    /// best one (repeat-induced false overlaps are bounded by repeat length).
    /// Arcs opening a haplotype bubble are kept for the bubble popper:
    /// dropping one branch at the fork would leave it as a dangling path.
    pub fn del_short(&mut self, ratio: f32, bubble_dist: u32) -> usize {
        let mut n = 0;
        for v in 0..self.n_vtx() as Vid {
            let live: Vec<usize> = self.range(v).filter(|&i| !self.arcs[i].del).collect();
            if live.len() < 2 {
                continue;
            }
            let bi = *live
                .iter()
                .max_by_key(|&&i| (self.arcs[i].ol, std::cmp::Reverse(i)))
                .unwrap();
            let best = self.arcs[bi];
            let thres = (best.ol as f32 * ratio + 0.499) as u32;
            for &i in &live {
                let a = self.arcs[i];
                if a.ol < thres && !(bubble_dist > 0 && self.opens_bubble(&best, &a, bubble_dist)) {
                    self.arcs[i].del = true;
                    n += 1;
                }
            }
        }
        if n > 0 {
            self.symm();
            self.cleanup();
        }
        n
    }

    /// Pop bubbles reachable within `max_dist` bases, keeping the path through
    /// the most reads (miniasm's topological sweep).
    pub fn pop_bubbles(&mut self, max_dist: u32) -> usize {
        let nv = self.n_vtx();
        let mut info = vec![BubInfo::default(); nv];
        let mut n_pop = 0;
        for v in 0..nv as Vid {
            if self.read_del[read_of(v) as usize] || self.out_n(v) < 2 {
                continue;
            }
            if self.bub_pop1(v, max_dist, &mut info) {
                n_pop += 1;
            }
        }
        if n_pop > 0 {
            self.symm();
            self.cleanup();
            // Reads left without any arc after popping are bubble debris.
            for r in 0..self.read_len.len() as u32 {
                if !self.read_del[r as usize]
                    && self.out_n(vid(r, true)) == 0
                    && self.out_n(vid(r, false)) == 0
                {
                    self.read_del[r as usize] = true;
                }
            }
            self.cleanup();
        }
        n_pop
    }

    fn bub_pop1(&mut self, v0: Vid, max_dist: u32, info: &mut [BubInfo]) -> bool {
        let mut stack: Vec<Vid> = vec![v0];
        let mut visited: Vec<Vid> = vec![v0];
        let mut traversed: Vec<usize> = Vec::new();
        info[v0 as usize] = BubInfo {
            s: true,
            c: 0,
            d: 0,
            dmax: 0,
            p: v0,
            r: 0,
        };
        let mut n_pending: i64 = 0;
        let mut ok = false;
        'sweep: while let Some(v) = stack.pop() {
            let (d, c, dm) = (
                info[v as usize].d,
                info[v as usize].c,
                info[v as usize].dmax,
            );
            let mut aborted = false;
            for i in self.range(v) {
                let a = self.arcs[i];
                if a.del {
                    continue;
                }
                let w = a.w;
                if w == v0 {
                    break 'sweep; // loop back to the source: not a bubble
                }
                traversed.push(i);
                if d + a.len > max_dist {
                    aborted = true;
                    break;
                }
                let t = &mut info[w as usize];
                if !t.s {
                    visited.push(w);
                    *t = BubInfo {
                        s: true,
                        c: c + 1,
                        d: d + a.len,
                        dmax: dm + a.len,
                        p: v,
                        r: 0,
                    };
                    t.r = self.in_n(w) as u32;
                    n_pending += 1;
                } else {
                    if c + 1 > t.c {
                        t.c = c + 1;
                        t.p = v;
                    }
                    if d + a.len < t.d {
                        t.d = d + a.len;
                    }
                    if dm + a.len > t.dmax {
                        t.dmax = dm + a.len;
                    }
                }
                let t = &mut info[w as usize];
                // Push a vertex once, when its last in-arc has been seen (more
                // arrivals than counted in-arcs would otherwise re-push it and
                // let tangles grow the sweep exponentially).
                if t.r == 0 {
                    continue;
                }
                t.r -= 1;
                if t.r == 0 {
                    if self.out_n(w) == 0 {
                        aborted = true; // reached a dead end
                        break;
                    }
                    stack.push(w);
                    n_pending -= 1;
                }
            }
            if aborted || stack.is_empty() {
                break;
            }
            if stack.len() == 1 && n_pending == 0 {
                // A genuine bubble's branches span the same stretch of genome;
                // branches of very different length are a repeat tangle.
                let t = &info[stack[0] as usize];
                // A heterozygous structural variant makes the branches
                // differ by up to ~10 kb; a repeat tangle by far more.
                ok = t.dmax - t.d <= (t.dmax / 10 + 1000).max(12_000);
                break;
            }
        }
        if ok {
            let sink = stack[0];
            for &i in &traversed {
                self.set_arc_pair(i, true);
            }
            let mut x = sink;
            let mut guard = 0usize;
            while x != v0 && guard <= visited.len() {
                let u = info[x as usize].p;
                for i in self.range(u) {
                    if self.arcs[i].w == x {
                        self.set_arc_pair(i, false);
                    }
                }
                x = u;
                guard += 1;
            }
        }
        for &x in &visited {
            info[x as usize] = BubInfo::default();
        }
        ok
    }

    /// Full simplification schedule.
    pub fn simplify(&mut self, p: &Params) {
        self.snapshot("s0_initial");
        self.transitive_reduction(p.gap_fuzz);
        self.snapshot("s1_transred");
        let max_ext = 4;
        let bub = 100_000;
        if p.rna {
            return;
        }
        self.cut_tips(max_ext);
        self.snapshot("s2_tips");
        // Remove repeat-induced arcs first: a false overlap is confined to the
        // repeat, so it is much shorter than the true successor's overlap,
        // which runs on into unique sequence. Popping bubbles before this
        // step lets a sweep through the repeat tangle discard the true path.
        let keep_bubbles = if p.keep_haplotypes { 0 } else { bub };
        for r in [0.5f32, 0.6, 0.7] {
            if self.del_short(r, keep_bubbles) > 0 {
                self.cut_tips(max_ext);
            }
            self.snapshot(&format!("s3_short{}", (r * 10.0) as u32));
        }
        self.cut_internal(1);
        self.snapshot("s4_internal");
        if !p.keep_haplotypes {
            self.pop_bubbles(bub);
        }
        self.snapshot("s5_bubbles");
        self.cut_tips(max_ext);
        self.snapshot("s6_final");
    }

    /// Arc `v -> w` if present.
    fn arc(&self, v: Vid, w: Vid) -> Option<Arc> {
        self.out(v).find(|a| a.w == w).copied()
    }

    /// Contract unitigs and lay out their sequences.
    pub fn unitigs(&self, reads: &ReadStore, p: &Params) -> Assembly {
        let nv = self.n_vtx();
        let mut used = vec![false; nv];
        let mut paths: Vec<(Vec<Vid>, bool)> = Vec::new();

        let is_internal = |v: Vid| -> bool {
            if self.in_n(v) != 1 {
                return false;
            }
            let pred = flip(self.out(flip(v)).next().unwrap().w);
            self.out_n(pred) == 1
        };

        // Pass 1: linear unitigs from their start vertices.
        for v in 0..nv as Vid {
            if used[v as usize] || self.read_del[read_of(v) as usize] {
                continue;
            }
            if self.out_n(v) == 0 && self.in_n(v) == 0 {
                // An isolated read is noise in a genome, but in transcript
                // data it is the full-length representative of its molecule
                // (every other read of it contained): keep one strand.
                if p.rna && !used[flip(v) as usize] && is_fwd(v) {
                    used[v as usize] = true;
                    used[flip(v) as usize] = true;
                    paths.push((vec![v], false));
                }
                continue;
            }
            if is_internal(v) {
                continue;
            }
            let mut path = vec![v];
            let mut cur = v;
            while self.out_n(cur) == 1 {
                let w = self.out(cur).next().unwrap().w;
                if self.in_n(w) != 1 || used[w as usize] || w == v || path.len() > nv {
                    break;
                }
                path.push(w);
                cur = w;
            }
            for &x in &path {
                used[x as usize] = true;
                used[flip(x) as usize] = true;
            }
            paths.push((path, false));
        }
        // Pass 2: pure cycles.
        for v in 0..nv as Vid {
            if used[v as usize] || self.read_del[read_of(v) as usize] || self.out_n(v) != 1 {
                continue;
            }
            let mut path = vec![v];
            let mut cur = v;
            let mut circular = false;
            loop {
                if self.out_n(cur) != 1 {
                    break;
                }
                let w = self.out(cur).next().unwrap().w;
                if w == v {
                    circular = true;
                    break;
                }
                if used[w as usize] || self.in_n(w) != 1 || path.len() > nv {
                    break;
                }
                path.push(w);
                cur = w;
            }
            for &x in &path {
                used[x as usize] = true;
                used[flip(x) as usize] = true;
            }
            paths.push((path, circular));
        }

        // Lay out sequences.
        let min_len = if p.rna { 100 } else { p.min_overlap.max(500) };
        let mut contigs: Vec<Contig> = Vec::new();
        for (path, circular) in paths {
            if path.len() < 2 && !p.rna {
                continue; // a lone read is not a unitig
            }
            let seq = self.layout(reads, &path, circular);
            if seq.len() < min_len && !circular {
                continue;
            }
            contigs.push(Contig {
                name: String::new(),
                seq,
                reads: path.iter().map(|&v| read_of(v)).collect(),
                circular,
                coverage: 0.0,
                multiplicity: 1,
                is_repeat: false,
                path,
            });
        }
        // Longest first, then name.
        contigs.sort_by_key(|c| std::cmp::Reverse(c.seq.len()));
        for (i, c) in contigs.iter_mut().enumerate() {
            c.name = format!("contig_{}", i + 1);
        }
        let links = self.links(&contigs);
        Assembly {
            contigs,
            links,
            alt: Vec::new(),
        }
    }

    /// Concatenate read prefixes along a path (exact anchor offsets).
    pub fn layout(&self, reads: &ReadStore, path: &[Vid], circular: bool) -> Vec<u8> {
        let mut seq: Vec<u8> = Vec::new();
        let n = path.len();
        for i in 0..n {
            let s = oriented_seq(reads, path[i]);
            let next = if i + 1 < n {
                Some(path[i + 1])
            } else if circular {
                Some(path[0])
            } else {
                None
            };
            match next.and_then(|w| self.arc(path[i], w)) {
                Some(a) => seq.extend_from_slice(&s[..(a.len as usize).min(s.len())]),
                None => seq.extend_from_slice(&s),
            }
        }
        seq
    }

    /// Links between unitig ends (for GFA).
    fn links(&self, contigs: &[Contig]) -> Vec<Link> {
        use std::collections::HashMap;
        // vertex -> (contig, as_start_of_forward)
        let mut start_of: HashMap<Vid, (usize, bool)> = HashMap::new();
        for (ci, c) in contigs.iter().enumerate() {
            if c.circular || c.path.is_empty() {
                continue;
            }
            start_of.insert(c.path[0], (ci, true));
            start_of.insert(flip(*c.path.last().unwrap()), (ci, false));
        }
        let mut links = Vec::new();
        for (ci, c) in contigs.iter().enumerate() {
            if c.circular || c.path.is_empty() {
                continue;
            }
            for (end_v, from_fwd) in [(*c.path.last().unwrap(), true), (flip(c.path[0]), false)] {
                for a in self.out(end_v) {
                    if let Some(&(cj, to_fwd)) = start_of.get(&a.w) {
                        links.push(Link {
                            from: ci,
                            from_fwd,
                            to: cj,
                            to_fwd,
                            overlap: a.ol,
                        });
                    }
                }
            }
        }
        links.sort_by_key(|l| (l.from, l.from_fwd, l.to, l.to_fwd));
        links.dedup_by(|a, b| {
            a.from == b.from && a.from_fwd == b.from_fwd && a.to == b.to && a.to_fwd == b.to_fwd
        });
        links
    }
}

/// The read sequence in a vertex's orientation.
pub(crate) fn oriented_seq(reads: &ReadStore, v: Vid) -> Vec<u8> {
    let r = reads.seq(read_of(v) as usize);
    if is_fwd(v) {
        r
    } else {
        revcomp(&r)
    }
}

/// Length of the repeating unit if `seq` consists of `n >= 2` direct copies
/// of it: most repeated minimizers recur at one offset `d` with `n*d ~ len`.
fn tandem_unit(seq: &[u8]) -> Option<usize> {
    use std::collections::HashMap;
    let sk = crate::minimizer::sketch(seq, 15, 10);
    if sk.len() < 50 {
        return None;
    }
    let mut at: HashMap<u64, Vec<(u32, bool)>> = HashMap::new();
    for m in &sk {
        at.entry(m.hash).or_default().push((m.pos, m.strand));
    }
    let len = seq.len() as f64;
    let mut diffs: Vec<u32> = Vec::new();
    for v in at.values() {
        for w in v.windows(2) {
            if w[0].1 == w[1].1 {
                diffs.push(w[1].0 - w[0].0);
            }
        }
    }
    // Need a sizeable share of the sketch repeated (copies of a noisy draft
    // share fewer minimizers, so 2% suffices).
    if (diffs.len() as f64) < 0.02 * sk.len() as f64 {
        return None;
    }
    diffs.sort_unstable();
    // Densest offset window of +-0.5%.
    let (mut best, mut best_d, mut lo) = (0usize, 0u32, 0usize);
    for hi in 0..diffs.len() {
        while (diffs[hi] - diffs[lo]) as f64 > 0.01 * diffs[hi] as f64 {
            lo += 1;
        }
        if hi + 1 - lo > best {
            best = hi + 1 - lo;
            best_d = diffs[(lo + hi) / 2];
        }
    }
    if (best as f64) < 0.6 * diffs.len() as f64 || best_d == 0 {
        return None;
    }
    let copies = (len / best_d as f64).round();
    if copies < 2.0 || (len - copies * best_d as f64).abs() > 0.02 * len {
        return None;
    }
    Some((len / copies).round() as usize)
}

/// Build, simplify, and lay out the assembly graph.
pub fn assemble_graph(reads: &ReadStore, overlaps: &[Overlap], p: &Params) -> Assembly {
    let mut g = StringGraph::from_overlaps(reads.lengths(), overlaps, &[]);
    g.simplify(p);
    g.unitigs(reads, p)
}

impl Assembly {
    /// Reduce circular contigs that are several head-to-tail copies of one
    /// unit (a small high-depth element such as an organelle, plasmid or
    /// phage read through more than once by reads longer than itself) to a
    /// single unit. Returns the number of contigs collapsed.
    pub fn collapse_tandem_circles(&mut self) -> usize {
        let mut n = 0usize;
        for c in self.contigs.iter_mut() {
            if !c.circular || c.seq.len() < 2000 || c.seq.len() > 4_000_000 {
                continue;
            }
            if let Some(unit) = tandem_unit(&c.seq) {
                c.seq.truncate(unit);
                n += 1;
            }
        }
        n
    }

    /// Serialise the assembly graph to GFA v1.
    pub fn to_gfa(&self) -> String {
        let mut v = Vec::new();
        let _ = self.write_gfa(&mut v);
        String::from_utf8(v).unwrap_or_default()
    }

    /// Stream the assembly graph as GFA v1.
    pub fn write_gfa<W: std::io::Write>(&self, out: &mut W) -> std::io::Result<()> {
        out.write_all(b"H\tVN:Z:1.0\n")?;
        for c in &self.contigs {
            write!(out, "S\t{}\t", c.name)?;
            out.write_all(&c.seq)?;
            writeln!(out, "\tLN:i:{}\tdp:f:{:.1}", c.seq.len(), c.coverage)?;
        }
        for l in &self.links {
            let fo = if l.from_fwd { '+' } else { '-' };
            let to = if l.to_fwd { '+' } else { '-' };
            writeln!(
                out,
                "L\t{}\t{}\t{}\t{}\t{}M",
                self.contigs[l.from].name, fo, self.contigs[l.to].name, to, l.overlap
            )?;
        }
        // A circular contig links to itself.
        for c in &self.contigs {
            if c.circular {
                writeln!(out, "L\t{}\t+\t{}\t+\t0M", c.name, c.name)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tandem_tests {
    use super::tandem_unit;

    fn rand_seq(n: usize, mut s: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn finds_repeated_units_only() {
        let u = rand_seq(16_500, 11);
        let two: Vec<u8> = u.iter().chain(u.iter()).copied().collect();
        assert_eq!(tandem_unit(&two), Some(16_500));
        let three: Vec<u8> = u.iter().chain(u.iter()).chain(u.iter()).copied().collect();
        assert_eq!(tandem_unit(&three), Some(16_500));
        assert_eq!(tandem_unit(&u), None);
        // A circle with one internal 2 kb repeat is not a tandem copy.
        let mut g = rand_seq(60_000, 5);
        let r = g[1000..3000].to_vec();
        g[40_000..42_000].copy_from_slice(&r);
        assert_eq!(tandem_unit(&g), None);
    }
}

#[cfg(test)]
mod bubble_tests {
    use super::*;
    use crate::config::{Params, ReadType};

    /// Reads of 40 kb every 3 kb over 360 kb of a diploid genome with a
    /// heterozygous structural variant at 175 kb: reads spanning it come from
    /// one haplotype or the other, and reads of different haplotypes stop
    /// overlapping across it. The first hap-2 read overlaps the fork read by
    /// less than 0.7x the hap-1 successor's overlap.
    fn sv_layout() -> (Vec<u32>, Vec<Overlap>) {
        const L: u32 = 40_000;
        const SV: u32 = 175_000;
        let starts: Vec<u32> = (0..=120).map(|i| i * 3000).collect();
        let hap: Vec<u8> = starts
            .iter()
            .map(|&s| {
                if !(s < SV && SV < s + L) {
                    0
                } else if [150_000, 156_000, 162_000, 168_000, 174_000].contains(&s) {
                    2
                } else {
                    1
                }
            })
            .collect();
        let mut ov = Vec::new();
        for i in 0..starts.len() {
            for j in i + 1..starts.len() {
                let (si, sj) = (starts[i], starts[j]);
                if sj >= si + L - 2000 {
                    break;
                }
                if hap[i] != 0 && hap[j] != 0 && hap[i] != hap[j] {
                    continue;
                }
                let ol = si + L - sj;
                ov.push(Overlap {
                    q: i as u32,
                    t: j as u32,
                    rev: false,
                    q_len: L,
                    t_len: L,
                    q_start: sj - si,
                    q_end: L,
                    t_start: 0,
                    t_end: ol,
                    first: (sj - si, 0),
                    last: (L - 17, ol - 17),
                    n_anchors: ol / 50,
                    divergence: 0.01,
                });
            }
        }
        (vec![L; starts.len()], ov)
    }

    #[test]
    fn heterozygous_sv_bubble_is_popped_not_broken() {
        let (lens, ov) = sv_layout();
        let mut g = StringGraph::from_overlaps(lens, &ov, &[]);
        let p = Params::for_read_type(ReadType::NanoHq);
        g.simplify(&p);
        // One unbranched path: a single read starts it and a single read ends it.
        let live: Vec<u32> = (0..g.read_len.len() as u32)
            .filter(|&r| !g.read_del[r as usize])
            .collect();
        let starts = live.iter().filter(|&&r| g.in_n(vid(r, true)) == 0).count();
        let ends = live.iter().filter(|&&r| g.out_n(vid(r, true)) == 0).count();
        let branching = live
            .iter()
            .filter(|&&r| g.out_n(vid(r, true)) > 1 || g.in_n(vid(r, true)) > 1)
            .count();
        assert_eq!((starts, ends, branching), (1, 1, 0));
    }
}
