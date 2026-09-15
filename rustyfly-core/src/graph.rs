//! Assembly (string / overlap) graph construction and simplification.
//!
//! Each read contributes two oriented vertices (forward / reverse). Dovetail
//! overlaps become directed edges carrying the length of new sequence they add.
//! The graph is then simplified following the classic Myers string-graph recipe:
//! contained-read removal → transitive reduction → tip trimming → simple bubble
//! popping → unitig (non-branching path) contraction. Output is a set of contigs
//! plus a GFA description of their connectivity.

use crate::config::Params;
use crate::overlap::Overlap;
use crate::seq::{revcomp, Record};

/// Vertex id: `read_index * 2 + orientation` (0 = forward, 1 = reverse).
type Vid = u32;

#[inline]
fn vid(read: u32, fwd: bool) -> Vid {
    read * 2 + if fwd { 0 } else { 1 }
}
#[inline]
fn flip(v: Vid) -> Vid {
    v ^ 1
}
#[inline]
fn read_of(v: Vid) -> u32 {
    v >> 1
}
#[inline]
fn is_fwd(v: Vid) -> bool {
    v & 1 == 0
}

/// Directed edge in the oriented overlap graph.
#[derive(Clone, Copy, Debug)]
struct Edge {
    /// Destination vertex.
    to: Vid,
    /// Overlap length (bp) on the destination read in its laid orientation.
    ov_len: u32,
    /// New sequence (bp) the destination contributes past the overlap.
    ext_len: u32,
}

/// A finished contig / unitig.
#[derive(Clone, Debug)]
pub struct Contig {
    /// Stable 1-based name, e.g. `contig_1`.
    pub name: String,
    /// Assembled sequence (uppercase ACGTN).
    pub seq: Vec<u8>,
    /// Reads laid into this contig (indices into the read array).
    pub reads: Vec<u32>,
    /// Whether the contig closes into a circle.
    pub circular: bool,
    /// Estimated read coverage (filled later by [`crate::repeat`]).
    pub coverage: f64,
    /// Estimated copy number / multiplicity.
    pub multiplicity: u32,
    /// Whether the contig is flagged as a collapsed repeat.
    pub is_repeat: bool,
    /// Oriented vertex path through the graph (retained for provenance).
    #[allow(dead_code)]
    path: Vec<Vid>,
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

/// Overlap classification result.
enum Classify {
    Internal,
    QueryContained,
    TargetContained,
    /// (`from`, `to`, `ov_len`) — `from` precedes `to` in layout.
    Arc(Vid, Vid, u32),
}

/// Decide what an overlap means geometrically (containment vs dovetail), using
/// the same overhang logic as established OLC assemblers, generalised to both
/// strands.
fn classify(o: &Overlap, p: &Params) -> Classify {
    let q5 = o.q_start;
    let q3 = o.q_len - o.q_end;
    // Effective target 5'/3' overhangs in the alignment frame.
    let (tl5, tl3) = if o.same_strand {
        (o.t_start, o.t_len - o.t_end)
    } else {
        (o.t_len - o.t_end, o.t_start)
    };
    let ext5 = q5.min(tl5);
    let ext3 = q3.min(tl3);
    let ovlp = o.mean_span();
    let extended = ovlp + ext5 + ext3;

    if ext5 > p.max_overhang
        || ext3 > p.max_overhang
        || (ovlp as f32) < (extended as f32) * (1.0 - p.overhang_ratio)
    {
        return Classify::Internal;
    }
    if q5 <= tl5 && q3 <= tl3 {
        return Classify::QueryContained;
    }
    if q5 >= tl5 && q3 >= tl3 {
        return Classify::TargetContained;
    }
    let t_orient = o.same_strand; // forward if same strand
    if q5 > tl5 {
        // q is on the left; layout q(fwd) -> t(orient).
        let to = vid(o.t, t_orient);
        Classify::Arc(vid(o.q, true), to, o.t_span())
    } else {
        // t is on the left; layout t(orient) -> q(fwd).
        let from = vid(o.t, t_orient);
        Classify::Arc(from, vid(o.q, true), o.q_span())
    }
}

/// Build, simplify, and lay out the assembly graph.
pub fn assemble_graph(reads: &[Record], overlaps: &[Overlap], p: &Params) -> Assembly {
    let n = reads.len();
    let nv = 2 * n;

    // ---- 1. Containment removal -----------------------------------------
    let mut contained = vec![false; n];
    let mut arcs: Vec<(Vid, Vid, u32)> = Vec::new();
    for o in overlaps {
        match classify(o, p) {
            Classify::Internal => {}
            Classify::QueryContained => contained[o.q as usize] = true,
            Classify::TargetContained => contained[o.t as usize] = true,
            Classify::Arc(from, to, ov) => arcs.push((from, to, ov)),
        }
    }

    // ---- 2. Build oriented adjacency over non-contained reads -----------
    let mut g: Vec<Vec<Edge>> = vec![Vec::new(); nv];
    let add_edge = |g: &mut Vec<Vec<Edge>>, from: Vid, to: Vid, ov: u32, reads: &[Record]| {
        let dst_len = reads[read_of(to) as usize].seq.len() as u32;
        let ext = dst_len.saturating_sub(ov);
        g[from as usize].push(Edge { to, ov_len: ov, ext_len: ext });
    };
    for &(from, to, ov) in &arcs {
        if contained[read_of(from) as usize] || contained[read_of(to) as usize] {
            continue;
        }
        // Primary edge and its reverse-complement twin.
        add_edge(&mut g, from, to, ov, reads);
        add_edge(&mut g, flip(to), flip(from), ov, reads);
    }

    // De-duplicate parallel edges, keeping the longest overlap.
    for adj in g.iter_mut() {
        adj.sort_by(|a, b| a.to.cmp(&b.to).then(b.ov_len.cmp(&a.ov_len)));
        adj.dedup_by(|a, b| a.to == b.to);
    }

    // ---- 3. Myers transitive reduction ----------------------------------
    let fuzz = transitive_fuzz(p);
    transitive_reduction(&mut g, fuzz);

    // ---- 4. Tip trimming -------------------------------------------------
    let tip_len = if p.rna { 0 } else { p.min_overlap as u32 * 4 };
    if tip_len > 0 {
        trim_tips(&mut g, reads, tip_len);
    }

    // ---- 5. Simple bubble popping ---------------------------------------
    if !p.keep_haplotypes {
        pop_bubbles(&mut g, reads);
    }

    // ---- 6. Unitig generation -------------------------------------------
    generate_unitigs(&g, reads, &contained, p)
}

/// Indel slop allowed when judging transitive triangles.
fn transitive_fuzz(p: &Params) -> u32 {
    // Scale with both overlap length and error tolerance.
    let base = (p.min_overlap as f32 * p.max_divergence).max(50.0);
    base as u32 + 100
}

/// Myers (2005) transitive reduction over the oriented graph.
fn transitive_reduction(g: &mut Vec<Vec<Edge>>, fuzz: u32) {
    const VACANT: u8 = 0;
    const INPLAY: u8 = 1;
    const ELIMINATED: u8 = 2;
    let nv = g.len();
    let mut mark = vec![VACANT; nv];
    // Per-edge removal flags.
    let mut remove: Vec<Vec<bool>> = g.iter().map(|a| vec![false; a.len()]).collect();

    for v in 0..nv {
        if g[v].is_empty() {
            continue;
        }
        // Order this vertex's edges by extension length ascending.
        let mut order: Vec<usize> = (0..g[v].len()).collect();
        order.sort_by_key(|&i| g[v][i].ext_len);
        for &i in &order {
            mark[g[v][i].to as usize] = INPLAY;
        }
        let longest = g[v][*order.last().unwrap()].ext_len + fuzz;

        for &i in &order {
            let w = g[v][i].to as usize;
            if mark[w] != INPLAY {
                continue;
            }
            let base = g[v][i].ext_len;
            // Examine w's out-edges in ascending extension order.
            let mut worder: Vec<usize> = (0..g[w].len()).collect();
            worder.sort_by_key(|&j| g[w][j].ext_len);
            for &j in &worder {
                if base + g[w][j].ext_len > longest {
                    break;
                }
                let x = g[w][j].to as usize;
                if mark[x] == INPLAY {
                    mark[x] = ELIMINATED;
                }
            }
        }

        for &i in &order {
            let w = g[v][i].to as usize;
            if mark[w] == ELIMINATED {
                remove[v][i] = true;
            }
            mark[w] = VACANT;
        }
    }

    // An edge is dropped if it OR its twin was marked. Find twins by matching
    // flip(to) -> flip(v).
    let drop_pair = |g: &Vec<Vec<Edge>>, v: usize, i: usize| -> Option<(usize, usize)> {
        let e = g[v][i];
        let tv = flip(e.to) as usize;
        let want = flip(v as Vid);
        g[tv]
            .iter()
            .position(|te| te.to == want)
            .map(|ti| (tv, ti))
    };

    // Compute final survival set.
    let mut survive: Vec<Vec<bool>> = g.iter().map(|a| vec![true; a.len()]).collect();
    for v in 0..nv {
        for i in 0..g[v].len() {
            if remove[v][i] {
                survive[v][i] = false;
                if let Some((tv, ti)) = drop_pair(g, v, i) {
                    survive[tv][ti] = false;
                }
            }
        }
    }

    for v in 0..nv {
        let adj = std::mem::take(&mut g[v]);
        let keep = &survive[v];
        g[v] = adj
            .into_iter()
            .enumerate()
            .filter_map(|(i, e)| if keep[i] { Some(e) } else { None })
            .collect();
    }
}

/// In-degree of a vertex via the symmetric twin relation.
#[inline]
fn in_degree(g: &[Vec<Edge>], v: Vid) -> usize {
    g[flip(v) as usize].len()
}
/// Out-degree of a vertex.
#[inline]
fn out_degree(g: &[Vec<Edge>], v: Vid) -> usize {
    g[v as usize].len()
}

/// Remove short dead-end tips (paths that terminate without rejoining).
fn trim_tips(g: &mut Vec<Vec<Edge>>, reads: &[Record], max_tip: u32) {
    let mut to_cut: Vec<(Vid, usize)> = Vec::new();
    for v in 0..g.len() as Vid {
        // A tip starts at a vertex with no incoming edges and a single path out.
        if in_degree(g, v) == 0 && out_degree(g, v) >= 1 {
            // Measure the dead-end path length.
            let mut len = reads[read_of(v) as usize].seq.len() as u32;
            let mut cur = v;
            let mut steps = 0;
            while out_degree(g, cur) == 1 && steps < 16 {
                let e = g[cur as usize][0];
                len += e.ext_len;
                if in_degree(g, e.to) > 1 {
                    // Rejoins the graph: if the dangling stub is short, cut it.
                    if len <= max_tip {
                        to_cut.push((cur, 0));
                    }
                    break;
                }
                if out_degree(g, e.to) == 0 {
                    // True dead end.
                    if len <= max_tip {
                        to_cut.push((v, usize::MAX)); // mark whole path
                    }
                    break;
                }
                cur = e.to;
                steps += 1;
            }
        }
    }
    // Apply cuts conservatively: drop the first edge of flagged tips and their
    // twins, plus isolate fully-dead short paths by clearing their out-edges.
    for (v, which) in to_cut {
        if which == usize::MAX {
            // Clear the path's leading edge to detach it.
            if !g[v as usize].is_empty() {
                let e = g[v as usize][0];
                clear_edge(g, v, e.to);
            }
        } else if which < g[v as usize].len() {
            let e = g[v as usize][which];
            clear_edge(g, v, e.to);
        }
    }
}

/// Remove the directed edge `from -> to` and its twin if present.
fn clear_edge(g: &mut Vec<Vec<Edge>>, from: Vid, to: Vid) {
    if let Some(pos) = g[from as usize].iter().position(|e| e.to == to) {
        g[from as usize].remove(pos);
    }
    let tf = flip(to);
    let tt = flip(from);
    if let Some(pos) = g[tf as usize].iter().position(|e| e.to == tt) {
        g[tf as usize].remove(pos);
    }
}

/// Pop simple bubbles: where a vertex has two out-edges that reconverge at a
/// common vertex one step later, keep the higher-overlap branch.
fn pop_bubbles(g: &mut Vec<Vec<Edge>>, _reads: &[Record]) {
    let nv = g.len();
    let mut to_remove: Vec<(Vid, Vid)> = Vec::new();
    for v in 0..nv as Vid {
        if out_degree(g, v) < 2 {
            continue;
        }
        // Collect (branch_mid, reconverge, ov) triples.
        let outs: Vec<Edge> = g[v as usize].clone();
        // Map reconvergence vertex -> list of (mid, ov_of_first_edge).
        use std::collections::HashMap;
        let mut targets: HashMap<Vid, Vec<(Vid, u32)>> = HashMap::new();
        for e in &outs {
            let mid = e.to;
            if out_degree(g, mid) == 1 && in_degree(g, mid) == 1 {
                let nxt = g[mid as usize][0].to;
                targets.entry(nxt).or_default().push((mid, e.ov_len));
            }
        }
        for (_end, mids) in targets {
            if mids.len() >= 2 {
                // Keep the branch whose first edge has the longest overlap.
                let best = mids
                    .iter()
                    .max_by_key(|(_, ov)| *ov)
                    .map(|(m, _)| *m)
                    .unwrap();
                for (m, _) in &mids {
                    if *m != best {
                        to_remove.push((v, *m));
                    }
                }
            }
        }
    }
    for (v, mid) in to_remove {
        clear_edge(g, v, mid);
    }
}

/// Contract maximal non-branching paths into unitigs and emit the assembly.
fn generate_unitigs(
    g: &[Vec<Edge>],
    reads: &[Record],
    contained: &[bool],
    p: &Params,
) -> Assembly {
    let nv = g.len();
    let mut used = vec![false; nv];
    let mut contigs: Vec<Contig> = Vec::new();
    // Map a vertex to (contig_index, is_start_orientation).
    let mut vertex_contig: Vec<Option<(usize, bool)>> = vec![None; nv];

    // Helper: is vertex an internal (mid-path) node?
    let is_internal = |v: Vid| -> bool {
        if in_degree(g, v) != 1 {
            return false;
        }
        // unique predecessor p; v internal iff out_degree(p)==1.
        let fv = flip(v);
        if g[fv as usize].len() != 1 {
            return false;
        }
        let x = g[fv as usize][0].to; // flip(v) -> x ; predecessor = flip(x)
        let pred = flip(x);
        out_degree(g, pred) == 1
    };

    // Build a contig from a starting vertex by walking forward.
    let build_from = |start: Vid,
                          used: &mut Vec<bool>,
                          vertex_contig: &mut Vec<Option<(usize, bool)>>,
                          contigs: &mut Vec<Contig>| {
        let mut path = vec![start];
        let mut cur = start;
        while out_degree(g, cur) == 1 {
            let e = g[cur as usize][0];
            if in_degree(g, e.to) != 1 || used[e.to as usize] || e.to == start {
                break;
            }
            path.push(e.to);
            cur = e.to;
        }
        // Build sequence and gather reads.
        let mut seq: Vec<u8> = oriented_seq(reads, path[0]);
        let mut members: Vec<u32> = vec![read_of(path[0])];
        for w in 1..path.len() {
            let from = path[w - 1];
            let e = g[from as usize]
                .iter()
                .find(|e| e.to == path[w])
                .copied()
                .unwrap();
            let s = oriented_seq(reads, path[w]);
            let ov = (e.ov_len as usize).min(s.len());
            seq.extend_from_slice(&s[ov..]);
            members.push(read_of(path[w]));
        }
        // Circular detection: does the last vertex link back to the first?
        let circular = g[cur as usize].iter().any(|e| e.to == start);

        let idx = contigs.len();
        for (i, &v) in path.iter().enumerate() {
            used[v as usize] = true;
            used[flip(v) as usize] = true; // suppress reverse-complement unitig
            vertex_contig[v as usize] = Some((idx, true));
            vertex_contig[flip(v) as usize] = Some((idx, false));
            let _ = i;
        }
        contigs.push(Contig {
            name: String::new(),
            seq,
            reads: members,
            circular,
            coverage: 0.0,
            multiplicity: 1,
            is_repeat: false,
            path,
        });
    };

    // Pass 1: start at path starts (non-internal vertices with out-edges).
    for v in 0..nv as Vid {
        if used[v as usize] {
            continue;
        }
        if out_degree(g, v) >= 1 && !is_internal(v) {
            build_from(v, &mut used, &mut vertex_contig, &mut contigs);
        }
    }
    // Pass 2: leftover cycles (every vertex internal) — walk from any unused.
    for v in 0..nv as Vid {
        if used[v as usize] {
            continue;
        }
        if out_degree(g, v) >= 1 {
            build_from(v, &mut used, &mut vertex_contig, &mut contigs);
        }
    }
    // Pass 3: isolated reads (no surviving edges) that are not contained.
    for r in 0..reads.len() as u32 {
        let v = vid(r, true);
        if used[v as usize] {
            continue;
        }
        if contained[r as usize] {
            continue;
        }
        if out_degree(g, v) == 0 && in_degree(g, v) == 0 {
            let idx = contigs.len();
            used[v as usize] = true;
            used[flip(v) as usize] = true;
            vertex_contig[v as usize] = Some((idx, true));
            contigs.push(Contig {
                name: String::new(),
                seq: reads[r as usize].seq.clone(),
                reads: vec![r],
                circular: false,
                coverage: 0.0,
                multiplicity: 1,
                is_repeat: false,
                path: vec![v],
            });
        }
    }

    // Name contigs and drop tiny fragments below the minimum overlap length
    // (unless RNA mode, where short transcripts are legitimate).
    let min_len = if p.rna {
        100
    } else {
        (p.min_overlap as usize).max(500)
    };
    let mut kept: Vec<Contig> = Vec::new();
    let mut remap: Vec<Option<usize>> = vec![None; contigs.len()];
    for (old_idx, mut c) in contigs.into_iter().enumerate() {
        if c.seq.len() < min_len && !c.circular {
            continue;
        }
        let new_idx = kept.len();
        c.name = format!("contig_{}", new_idx + 1);
        remap[old_idx] = Some(new_idx);
        kept.push(c);
    }

    // Build links between surviving contigs from inter-unitig edges.
    let mut links: Vec<Link> = Vec::new();
    for v in 0..nv as Vid {
        if let Some((from_c, from_fwd)) = vertex_contig[v as usize] {
            // Only consider the contig's terminal vertex as a link source.
            for e in &g[v as usize] {
                if let Some((to_c, to_fwd)) = vertex_contig[e.to as usize] {
                    if from_c == to_c {
                        continue;
                    }
                    if let (Some(fc), Some(tc)) = (remap[from_c], remap[to_c]) {
                        links.push(Link {
                            from: fc,
                            from_fwd,
                            to: tc,
                            to_fwd,
                            overlap: e.ov_len,
                        });
                    }
                }
            }
        }
    }
    // Deduplicate links.
    links.sort_by_key(|l| (l.from, l.from_fwd, l.to, l.to_fwd));
    links.dedup_by(|a, b| {
        a.from == b.from && a.from_fwd == b.from_fwd && a.to == b.to && a.to_fwd == b.to_fwd
    });

    Assembly {
        contigs: kept,
        links,
    }
}

/// The read sequence in a vertex's orientation.
fn oriented_seq(reads: &[Record], v: Vid) -> Vec<u8> {
    let r = &reads[read_of(v) as usize].seq;
    if is_fwd(v) {
        r.clone()
    } else {
        revcomp(r)
    }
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
        s
    }
}
