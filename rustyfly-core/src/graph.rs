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
use crate::seq::{revcomp, Record};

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
    idx: Vec<u32>,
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
    /// Build the graph from overlaps: mark contained reads, add every dovetail
    /// as an arc pair (arc + reverse-complement twin), drop contained reads.
    pub fn from_overlaps(reads: &[Record], overlaps: &[Overlap]) -> Self {
        let n = reads.len();
        let read_len: Vec<u32> = reads.iter().map(|r| r.seq.len() as u32).collect();
        let mut contained = vec![false; n];
        let mut contained_by = vec![u32::MAX; n];
        let mut arcs: Vec<Arc> = Vec::with_capacity(overlaps.len() * 2);
        for o in overlaps {
            let (ql, tl) = (o.q_len, o.t_len);
            let (qs, qe, ts, te) = (o.q_start, o.q_end, o.t_start, o.t_end);
            if qs <= ts && ql - qe <= tl - te {
                contained[o.q as usize] = true;
                contained_by[o.q as usize] = o.t;
                continue;
            }
            if qs >= ts && ql - qe >= tl - te {
                contained[o.t as usize] = true;
                contained_by[o.t as usize] = o.q;
                continue;
            }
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
            names: reads.iter().map(|r| r.id.clone()).collect(),
            contained_by,
            read_len,
            read_del: contained,
            arcs,
            idx: Vec::new(),
        };
        g.cleanup();
        g
    }

    /// Write live arcs and deleted reads to `<debug_dir>/<tag>.tsv`.
    pub fn snapshot(&self, tag: &str) {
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
                    if by == u32::MAX { "-".to_string() } else { self.names[by as usize].clone() }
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
        self.idx[v as usize] as usize..self.idx[v as usize + 1] as usize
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
        let mut idx = vec![0u32; nv + 1];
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
            let ok = self.arcs[self.range(tv)].iter().any(|b| !b.del && b.w == want);
            if !ok {
                kill.push(i);
            }
        }
        for &i in &kill {
            self.arcs[i].del = true;
        }
        kill.len()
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

    /// Remove short dead-end paths (at most `max_ext` reads).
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
            if self.extend(v, max_ext, &mut path) == End::Mergeable {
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

    /// At branching vertices drop arcs whose overlap is much shorter than the
    /// best one (repeat-induced false overlaps are bounded by repeat length).
    pub fn del_short(&mut self, ratio: f32) -> usize {
        let mut n = 0;
        for v in 0..self.n_vtx() as Vid {
            let live: Vec<usize> = self.range(v).filter(|&i| !self.arcs[i].del).collect();
            if live.len() < 2 {
                continue;
            }
            let best = live.iter().map(|&i| self.arcs[i].ol).max().unwrap();
            let thres = (best as f32 * ratio + 0.499) as u32;
            for &i in &live {
                if self.arcs[i].ol < thres {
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
        'sweep: loop {
            let v = match stack.pop() {
                Some(x) => x,
                None => break,
            };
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
                t.r = t.r.saturating_sub(1);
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
                ok = t.dmax - t.d <= t.dmax / 10 + 1000;
                break;
            }
        }
        if ok {
            let sink = stack[0];
            for &i in &traversed {
                self.arcs[i].del = true;
            }
            let mut x = sink;
            let mut guard = 0usize;
            while x != v0 && guard <= visited.len() {
                let u = info[x as usize].p;
                for i in self.range(u) {
                    if self.arcs[i].w == x {
                        self.arcs[i].del = false;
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
        let bub = 50_000;
        if p.rna {
            return;
        }
        self.cut_tips(max_ext);
        self.snapshot("s2_tips");
        // Remove repeat-induced arcs first: a false overlap is confined to the
        // repeat, so it is much shorter than the true successor's overlap,
        // which runs on into unique sequence. Popping bubbles before this
        // step lets a sweep through the repeat tangle discard the true path.
        for r in [0.5f32, 0.6, 0.7] {
            if self.del_short(r) > 0 {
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
    pub fn unitigs(&self, reads: &[Record], p: &Params) -> Assembly {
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
        let min_len = if p.rna {
            100
        } else {
            p.min_overlap.max(500)
        };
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
        contigs.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));
        for (i, c) in contigs.iter_mut().enumerate() {
            c.name = format!("contig_{}", i + 1);
        }
        let links = self.links(&contigs);
        Assembly { contigs, links }
    }

    /// Concatenate read prefixes along a path (exact anchor offsets).
    pub fn layout(&self, reads: &[Record], path: &[Vid], circular: bool) -> Vec<u8> {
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
pub(crate) fn oriented_seq(reads: &[Record], v: Vid) -> Vec<u8> {
    let r = &reads[read_of(v) as usize].seq;
    if is_fwd(v) {
        r.clone()
    } else {
        revcomp(r)
    }
}

/// Build, simplify, and lay out the assembly graph.
pub fn assemble_graph(reads: &[Record], overlaps: &[Overlap], p: &Params) -> Assembly {
    let mut g = StringGraph::from_overlaps(reads, overlaps);
    g.simplify(p);
    g.unitigs(reads, p)
}

impl Assembly {
    /// Serialise the assembly graph to GFA v1.
    pub fn to_gfa(&self) -> String {
        let mut s = String::from("H\tVN:Z:1.0\n");
        for c in &self.contigs {
            let seq = std::str::from_utf8(&c.seq).unwrap_or("*");
            s.push_str(&format!(
                "S\t{}\t{}\tLN:i:{}\tdp:f:{:.1}\n",
                c.name,
                seq,
                c.seq.len(),
                c.coverage
            ));
        }
        for l in &self.links {
            let fo = if l.from_fwd { '+' } else { '-' };
            let to = if l.to_fwd { '+' } else { '-' };
            s.push_str(&format!(
                "L\t{}\t{}\t{}\t{}\t{}M\n",
                self.contigs[l.from].name, fo, self.contigs[l.to].name, to, l.overlap
            ));
        }
        // A circular contig links to itself.
        for c in &self.contigs {
            if c.circular {
                s.push_str(&format!("L\t{}\t+\t{}\t+\t0M\n", c.name, c.name));
            }
        }
        s
    }
}
