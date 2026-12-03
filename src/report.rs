//! Self-contained HTML run report (`report.html`).
//!
//! The report holds the run (inputs, read type, time, memory), the assembly
//! statistics and figures, and a per-contig table. Genome statistics (N/L
//! metrics, GC/AT/N content, length and GC distributions, 6-frame codon
//! usage) come from [`rustyomestats`] when the `report` feature is enabled
//! (the default); its CSV tables and PNG figures are kept in `stats/` next to
//! the report, and the figures are embedded so that `report.html` is a single
//! shareable file. The cumulative-length (Nx) curve and the GC/depth map of
//! the contigs are drawn here as inline SVG.

use crate::stats::Stats;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// One contig row of the report.
pub struct ContigRow {
    pub name: String,
    pub len: u64,
    pub depth: f64,
    pub gc: f64,
    pub circular: bool,
    pub repeat: bool,
}

impl ContigRow {
    /// Row for a contig sequence.
    pub fn new(name: &str, seq: &[u8], depth: f64, circular: bool, repeat: bool) -> Self {
        let (mut gc, mut at) = (0u64, 0u64);
        for &b in seq {
            match b {
                b'G' | b'C' | b'g' | b'c' => gc += 1,
                b'A' | b'T' | b'a' | b't' => at += 1,
                _ => {}
            }
        }
        ContigRow {
            name: name.to_string(),
            len: seq.len() as u64,
            depth,
            gc: if gc + at > 0 {
                100.0 * gc as f64 / (gc + at) as f64
            } else {
                0.0
            },
            circular,
            repeat,
        }
    }
}

/// Everything the report shows about a run.
pub struct ReportInput<'a> {
    pub command: String,
    pub read_type: &'a str,
    pub mode: &'a str,
    pub threads: usize,
    pub mem_limit_mb: u64,
    pub inputs: &'a [String],
    pub reads: usize,
    pub read_bases: u64,
    pub filtered: usize,
    pub seconds: f64,
    pub peak_mb: u64,
    pub stats: &'a Stats,
    pub contigs: Vec<ContigRow>,
    /// `(file, description)` of every output written.
    pub outputs: Vec<(String, String)>,
}

/// Contigs beyond which the per-contig table is truncated.
const TABLE_MAX: usize = 2000;
/// Contigs beyond which 6-frame codon usage is skipped (its table has
/// 384 rows per contig).
#[cfg(feature = "report")]
const CODON_MAX_CONTIGS: usize = 2_000;

/// Write `report.html` (and `stats/` with the rustyomestats tables and
/// figures) for the assembly in `fasta`. Returns the report path.
pub fn write_report(out_dir: &Path, fasta: &Path, inp: &ReportInput) -> Result<PathBuf, String> {
    let stats_dir = out_dir.join("stats");
    let (genome, figures, note) = genome_statistics(fasta, &stats_dir, inp.contigs.len());
    let html = render(inp, &genome, &figures, note.as_deref());
    let path = out_dir.join("report.html");
    std::fs::write(&path, html).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    Ok(path)
}

/// A figure: title, caption, PNG bytes.
type Figure = (String, String, Vec<u8>);
/// Genome statistics `(metric, value)`, figures, and a note on anything
/// left out.
type GenomeStats = (Vec<(String, String)>, Vec<Figure>, Option<String>);

/// Genome statistics `(metric, value)` and figures from rustyomestats, plus a
/// note when part of them could not be produced.
#[cfg(feature = "report")]
fn genome_statistics(fasta: &Path, dir: &Path, n_contigs: usize) -> GenomeStats {
    use rustyomestats::{codon, io_utils, stats, visualization as viz};
    let run = || -> Result<GenomeStats, String> {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
        let recs =
            io_utils::load_all_records(&[fasta.to_path_buf()]).map_err(|e| format!("{e:#}"))?;
        stats::compute_length_stats(&recs, 1000, dir).map_err(|e| format!("{e:#}"))?;
        let mut note = None;
        if n_contigs <= CODON_MAX_CONTIGS {
            codon::compute_absolute_codon_density(&recs, dir).map_err(|e| format!("{e:#}"))?;
        } else {
            note = Some(format!(
                "6-frame codon usage skipped ({n_contigs} contigs; limit {CODON_MAX_CONTIGS})."
            ));
        }
        drop(recs);
        let summary = read_summary(&dir.join("summary_stats.csv"));
        let plots: Vec<(&str, &str, Option<PathBuf>)> = vec![
            (
                "Contig length distribution",
                "Number of contigs per length bin (log10 axis).",
                viz::plot_length_hist(dir),
            ),
            (
                "GC content",
                "Distribution of per-contig GC%.",
                viz::plot_gc_distribution(dir),
            ),
            (
                "GC content vs length",
                "Per-contig GC% against length: one population per genome in a metagenome.",
                viz::plot_gc_vs_length(dir),
            ),
            (
                "Codon usage",
                "Density of each of the 64 codons over all six reading frames (no gene prediction is run, so rustyomestats' FragGeneScan series is empty).",
                viz::plot_codon_usage_bar(dir),
            ),
            (
                "Codon usage by reading frame",
                "Codon density in each of the six frames.",
                viz::plot_codon_heatmap_by_frame(dir),
            ),
        ];
        let mut figs = Vec::new();
        for (title, caption, png) in plots {
            if let Some(bytes) = png.and_then(|p| std::fs::read(p).ok()) {
                figs.push((title.to_string(), caption.to_string(), bytes));
            }
        }
        Ok((summary, figs, note))
    };
    match run() {
        Ok(x) => x,
        Err(e) => (
            Vec::new(),
            Vec::new(),
            Some(format!("rustyomestats statistics failed: {e}")),
        ),
    }
}

#[cfg(not(feature = "report"))]
fn genome_statistics(_fasta: &Path, _dir: &Path, _n_contigs: usize) -> GenomeStats {
    (
        Vec::new(),
        Vec::new(),
        Some("Built without the `report` feature: rustyomestats statistics and figures are not included.".into()),
    )
}

/// `metric,value` rows of rustyomestats' `summary_stats.csv`.
#[cfg(feature = "report")]
fn read_summary(path: &Path) -> Vec<(String, String)> {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(_) => return Vec::new(),
    };
    text.lines()
        .skip(1)
        .filter_map(|l| {
            let (m, v) = l.split_once(',')?;
            Some((m.trim().to_string(), v.trim().to_string()))
        })
        .collect()
}

/// Standard base64 (RFC 4648) of `data`.
fn base64(data: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for c in data.chunks(3) {
        let n = (c[0] as u32) << 16
            | (*c.get(1).unwrap_or(&0) as u32) << 8
            | *c.get(2).unwrap_or(&0) as u32;
        out.push(T[(n >> 18) as usize & 63] as char);
        out.push(T[(n >> 12) as usize & 63] as char);
        out.push(if c.len() > 1 {
            T[(n >> 6) as usize & 63] as char
        } else {
            '='
        });
        out.push(if c.len() > 2 {
            T[n as usize & 63] as char
        } else {
            '='
        });
    }
    out
}

/// HTML-escape text.
fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// `1234567` -> `1,234,567`.
fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// Human-readable length (`4.64 Mb`).
fn bp(n: u64) -> String {
    match n {
        0..=9_999 => format!("{} bp", thousands(n)),
        10_000..=999_999 => format!("{:.1} kb", n as f64 / 1e3),
        1_000_000..=999_999_999 => format!("{:.2} Mb", n as f64 / 1e6),
        _ => format!("{:.2} Gb", n as f64 / 1e9),
    }
}

/// Wall time as `1:23:45` / `12:34` / `5.6 s`.
fn duration(s: f64) -> String {
    let t = s.round() as u64;
    if s < 60.0 {
        format!("{s:.1} s")
    } else if t < 3600 {
        format!("{}:{:02}", t / 60, t % 60)
    } else {
        format!("{}:{:02}:{:02}", t / 3600, (t / 60) % 60, t % 60)
    }
}

/// Today's date (UTC) as `YYYY-MM-DD`.
fn today() -> String {
    let days = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() / 86_400)
        .unwrap_or(0) as i64;
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}")
}

/// Cumulative contig length against contig rank (an Nx curve): longest
/// contigs first, with the N50 and N90 levels marked.
fn nx_svg(contigs: &[ContigRow]) -> String {
    let mut lens: Vec<u64> = contigs.iter().map(|c| c.len).collect();
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = lens.iter().sum();
    if total == 0 {
        return String::new();
    }
    let (w, h, l, r, t, b) = (760.0, 420.0, 96.0, 24.0, 24.0, 56.0);
    let pw = w - l - r;
    let ph = h - t - b;
    let n = lens.len() as f64;
    let mut pts = String::new();
    let mut acc = 0u64;
    let step = (lens.len() / 1500).max(1);
    let _ = write!(pts, "{l:.1},{:.1} ", t + ph);
    for (i, &x) in lens.iter().enumerate() {
        acc += x;
        if i % step == 0 || i + 1 == lens.len() {
            let px = l + pw * (i + 1) as f64 / n;
            let py = t + ph * (1.0 - acc as f64 / total as f64);
            let _ = write!(pts, "{px:.1},{py:.1} ");
        }
    }
    let mut s = format!(
        r#"<svg viewBox="0 0 {w} {h}" class="fig" role="img" aria-label="Cumulative length curve">"#
    );
    for (frac, label) in [(0.5, "N50"), (0.9, "N90")] {
        let y = t + ph * (1.0 - frac);
        let _ = write!(
            s,
            r#"<line x1="{l}" x2="{}" y1="{y:.1}" y2="{y:.1}" class="guide"/><text x="{}" y="{:.1}" class="tick" text-anchor="end">{label}</text>"#,
            l + pw,
            l + pw,
            y - 6.0
        );
    }
    for k in 0..=4 {
        let y = t + ph * (1.0 - k as f64 / 4.0);
        let _ = write!(
            s,
            r#"<text x="{}" y="{:.1}" class="tick" text-anchor="end">{}</text>"#,
            l - 10.0,
            y + 5.0,
            bp(total * k / 4)
        );
    }
    let _ = write!(
        s,
        r#"<polyline points="{pts}" class="curve"/><line x1="{l}" x2="{l}" y1="{t}" y2="{}" class="axis"/><line x1="{l}" x2="{}" y1="{}" y2="{}" class="axis"/><text x="{}" y="{}" class="label" text-anchor="middle">contigs, longest first ({})</text></svg>"#,
        t + ph,
        l + pw,
        t + ph,
        t + ph,
        l + pw / 2.0,
        h - 10.0,
        thousands(lens.len() as u64)
    );
    s
}

/// Contigs by GC% (x) and read depth (y, log scale), area proportional to
/// length: each genome of a metagenome forms its own cloud.
fn gc_depth_svg(contigs: &[ContigRow]) -> String {
    let pts: Vec<&ContigRow> = contigs
        .iter()
        .filter(|c| c.depth > 0.0 && c.len > 0)
        .collect();
    if pts.is_empty() {
        return String::new();
    }
    let (w, h, l, r, t, b) = (760.0, 420.0, 96.0, 24.0, 24.0, 64.0);
    let pw = w - l - r;
    let ph = h - t - b;
    let gmin = pts
        .iter()
        .map(|c| c.gc)
        .fold(f64::MAX, f64::min)
        .floor()
        .max(0.0);
    let gmax = pts
        .iter()
        .map(|c| c.gc)
        .fold(f64::MIN, f64::max)
        .ceil()
        .min(100.0);
    let (gmin, gmax) = if gmax - gmin < 10.0 {
        ((gmin - 5.0).max(0.0), (gmax + 5.0).min(100.0))
    } else {
        (gmin, gmax)
    };
    let dmax = pts
        .iter()
        .map(|c| c.depth)
        .fold(1.0f64, f64::max)
        .log10()
        .ceil()
        .max(1.0);
    let dmin = pts
        .iter()
        .map(|c| c.depth)
        .fold(f64::MAX, f64::min)
        .max(0.1)
        .log10()
        .floor();
    let lmax = pts.iter().map(|c| c.len).max().unwrap_or(1) as f64;
    let x = |g: f64| l + pw * (g - gmin) / (gmax - gmin).max(1e-9);
    let y = |d: f64| t + ph * (1.0 - (d.max(1e-3).log10() - dmin) / (dmax - dmin).max(1e-9));
    let mut s = format!(
        r#"<svg viewBox="0 0 {w} {h}" class="fig" role="img" aria-label="GC content against depth">"#
    );
    let mut e = dmin as i32;
    while e as f64 <= dmax {
        let yy = y(10f64.powi(e));
        let _ = write!(
            s,
            r#"<line x1="{l}" x2="{}" y1="{yy:.1}" y2="{yy:.1}" class="grid"/><text x="{}" y="{:.1}" class="tick" text-anchor="end">{}×</text>"#,
            l + pw,
            l - 10.0,
            yy + 5.0,
            if e >= 0 {
                thousands(10u64.pow(e as u32))
            } else {
                format!("{}", 10f64.powi(e))
            }
        );
        e += 1;
    }
    let mut g = (gmin / 5.0).ceil() * 5.0;
    while g <= gmax {
        let xx = x(g);
        let _ = write!(
            s,
            r#"<line x1="{xx:.1}" x2="{xx:.1}" y1="{t}" y2="{}" class="grid"/><text x="{xx:.1}" y="{}" class="tick" text-anchor="middle">{g:.0}%</text>"#,
            t + ph,
            t + ph + 22.0
        );
        g += 5.0;
    }
    // Largest first so that small contigs stay visible on top.
    let mut order: Vec<&&ContigRow> = pts.iter().collect();
    order.sort_by_key(|c| std::cmp::Reverse(c.len));
    for c in order.iter().take(5000) {
        let rad = 2.0 + 14.0 * (c.len as f64 / lmax).sqrt();
        let _ = write!(
            s,
            r#"<circle cx="{:.1}" cy="{:.1}" r="{rad:.1}" class="{}"><title>{} · {} · {:.1}× · GC {:.1}%</title></circle>"#,
            x(c.gc),
            y(c.depth),
            if c.circular { "dot circ" } else { "dot" },
            esc(&c.name),
            bp(c.len),
            c.depth,
            c.gc
        );
    }
    let _ = write!(
        s,
        r#"<line x1="{l}" x2="{l}" y1="{t}" y2="{}" class="axis"/><line x1="{l}" x2="{}" y1="{}" y2="{}" class="axis"/><text x="{}" y="{}" class="label" text-anchor="middle">GC content</text><text x="20" y="{}" class="label" text-anchor="middle" transform="rotate(-90 20 {})">read depth</text></svg>"#,
        t + ph,
        l + pw,
        t + ph,
        t + ph,
        l + pw / 2.0,
        h - 10.0,
        t + ph / 2.0,
        t + ph / 2.0
    );
    s
}

/// The report page.
fn render(
    inp: &ReportInput,
    genome: &[(String, String)],
    figures: &[Figure],
    note: Option<&str>,
) -> String {
    let st = inp.stats;
    let mut h =
        String::with_capacity(64 * 1024 + figures.iter().map(|f| f.2.len() * 4 / 3).sum::<usize>());
    let _ = write!(
        h,
        r#"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>RustyFly report</title>
<style>
:root {{ --ink:#1c2430; --muted:#5d6b7c; --line:#e3e8ef; --bg:#f6f8fb; --card:#fff;
        --accent:#0f6e8c; --accent2:#e07a1f; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
       color:var(--ink); background:var(--bg); }}
header {{ background:linear-gradient(120deg,#0b3954,#0f6e8c 60%,#1b998b); color:#fff; padding:34px 0 30px; }}
.wrap {{ max-width:1120px; margin:0 auto; padding:0 24px; }}
header h1 {{ margin:0; font-size:30px; letter-spacing:.3px; }}
header p {{ margin:6px 0 0; opacity:.88; }}
header code {{ background:rgba(255,255,255,.14); padding:2px 6px; border-radius:4px; font-size:13px; }}
.cards {{ display:grid; grid-template-columns:repeat(4,1fr); gap:14px; margin:-22px 0 8px; }}
@media (max-width: 760px) {{ .cards {{ grid-template-columns:repeat(2,1fr); }} }}
.card {{ background:var(--card); border-radius:10px; padding:14px 16px; box-shadow:0 1px 3px rgba(16,24,40,.08),0 1px 2px rgba(16,24,40,.04); }}
.card .v {{ font-size:22px; font-weight:650; }}
.card .k {{ color:var(--muted); font-size:12px; text-transform:uppercase; letter-spacing:.6px; }}
section {{ background:var(--card); border-radius:12px; padding:22px 26px; margin:18px 0;
          box-shadow:0 1px 3px rgba(16,24,40,.06); }}
h2 {{ margin:0 0 14px; font-size:19px; }}
h3 {{ margin:22px 0 6px; font-size:15px; }}
table {{ border-collapse:collapse; width:100%; font-size:13.5px; }}
th, td {{ text-align:left; padding:6px 10px; border-bottom:1px solid var(--line); }}
th {{ color:var(--muted); font-weight:600; font-size:12px; text-transform:uppercase; letter-spacing:.4px; }}
td.n, th.n {{ text-align:right; font-variant-numeric:tabular-nums; }}
tbody tr:nth-child(even) {{ background:#fafbfd; }}
.kv {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(250px,1fr)); gap:4px 28px; }}
.kv div {{ display:flex; justify-content:space-between; border-bottom:1px dashed var(--line); padding:4px 0; }}
.kv span:first-child {{ color:var(--muted); }}
figure {{ margin:10px 0 24px; }}
figure img, svg.fig {{ width:100%; height:auto; border:1px solid var(--line); border-radius:8px; background:#fff; }}
figcaption {{ color:var(--muted); font-size:13px; margin-top:6px; }}
.grid2 {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(460px,1fr)); gap:18px; }}
.tag {{ display:inline-block; padding:1px 7px; border-radius:10px; font-size:12px; background:#e6f4f1; color:#11695c; }}
.tag.lin {{ background:#eef1f5; color:#5d6b7c; }}
.note {{ background:#fff7ec; border-left:4px solid var(--accent2); padding:8px 12px; border-radius:6px; color:#7a4b12; }}
svg .axis {{ stroke:#8a97a8; stroke-width:1; }}
svg .grid {{ stroke:#eef1f5; stroke-width:1; }}
svg .guide {{ stroke:#e07a1f; stroke-width:1; stroke-dasharray:4 4; }}
svg .curve {{ fill:none; stroke:#0f6e8c; stroke-width:2.2; }}
svg .tick {{ fill:#5d6b7c; font-size:15px; }}
svg .label {{ fill:#1c2430; font-size:16px; }}
svg .dot {{ fill:rgba(15,110,140,.38); stroke:#0f6e8c; stroke-width:.8; }}
svg .dot.circ {{ fill:rgba(224,122,31,.45); stroke:#c2600c; }}
footer {{ color:var(--muted); font-size:12.5px; padding:10px 0 40px; }}
code.cmd {{ display:block; white-space:pre-wrap; word-break:break-all; background:#f1f4f8; padding:10px 12px; border-radius:6px; font-size:12.5px; }}
</style>
</head>
<body>
<header><div class="wrap">
<h1>RustyFly assembly report</h1>
<p>RustyFly {ver} · {date} · {mode} · {rt}</p>
</div></header>
<div class="wrap">
"#,
        ver = crate::VERSION,
        date = today(),
        mode = esc(inp.mode),
        rt = esc(inp.read_type),
    );
    // Headline cards.
    let cards = [
        (thousands(st.n_contigs as u64), "contigs"),
        (bp(st.total_len), "total length"),
        (bp(st.n50), "N50"),
        (bp(st.largest), "largest contig"),
        (st.n_circular.to_string(), "circular"),
        (format!("{:.1}×", st.mean_depth), "mean depth"),
        (duration(inp.seconds), "wall time"),
        (format!("{} MB", thousands(inp.peak_mb)), "peak memory"),
    ];
    h.push_str("<div class=\"cards\">");
    for (v, k) in cards {
        let _ = write!(
            h,
            r#"<div class="card"><div class="v">{}</div><div class="k">{}</div></div>"#,
            esc(&v),
            k
        );
    }
    h.push_str("</div>\n");

    // Run.
    h.push_str("<section><h2>Run</h2><div class=\"kv\">");
    let run_rows = [
        ("Read type", inp.read_type.to_string()),
        ("Mode", inp.mode.to_string()),
        ("Reads", thousands(inp.reads as u64)),
        (
            "Read bases",
            format!("{} ({})", thousands(inp.read_bases), bp(inp.read_bases)),
        ),
        (
            "Reads skipped by the filter",
            thousands(inp.filtered as u64),
        ),
        ("Threads", inp.threads.to_string()),
        (
            "Memory limit",
            format!("{} MB", thousands(inp.mem_limit_mb)),
        ),
        ("Peak memory", format!("{} MB", thousands(inp.peak_mb))),
        ("Wall time", duration(inp.seconds)),
    ];
    for (k, v) in run_rows {
        let _ = write!(h, "<div><span>{k}</span><span>{}</span></div>", esc(&v));
    }
    h.push_str("</div><h3>Command</h3>");
    let _ = write!(h, r#"<code class="cmd">{}</code>"#, esc(&inp.command));
    h.push_str("<h3>Inputs</h3><ul>");
    for f in inp.inputs {
        let _ = write!(h, "<li><code>{}</code></li>", esc(f));
    }
    h.push_str("</ul></section>\n");

    // Assembly statistics.
    h.push_str("<section><h2>Assembly statistics</h2>");
    if let Some(n) = note {
        let _ = write!(h, r#"<p class="note">{}</p>"#, esc(n));
    }
    h.push_str("<div class=\"kv\">");
    let label = |m: &str| -> String {
        match m {
            "num_sequences" => "Sequences".into(),
            "total_bp" => "Total length (bp)".into(),
            "max_length" => "Longest (bp)".into(),
            "min_length" => "Shortest (bp)".into(),
            "gc_percent" => "GC %".into(),
            "at_percent" => "AT %".into(),
            "n_percent" => "N %".into(),
            other => other.to_string(),
        }
    };
    if genome.is_empty() {
        for (k, v) in [
            ("Sequences", thousands(st.n_contigs as u64)),
            ("Total length (bp)", thousands(st.total_len)),
            ("Longest (bp)", thousands(st.largest)),
            ("N50", thousands(st.n50)),
        ] {
            let _ = write!(h, "<div><span>{k}</span><span>{}</span></div>", esc(&v));
        }
    } else {
        for (m, v) in genome {
            let shown = match v.parse::<f64>() {
                Ok(x) if m.ends_with("percent") => format!("{x:.2}"),
                Ok(x) => thousands(x.round().max(0.0) as u64),
                Err(_) => v.clone(),
            };
            let _ = write!(
                h,
                "<div><span>{}</span><span>{}</span></div>",
                esc(&label(m)),
                esc(&shown)
            );
        }
    }
    let _ = write!(
        h,
        "<div><span>Circular contigs</span><span>{}</span></div><div><span>Repeat contigs</span><span>{}</span></div><div><span>Mean read depth</span><span>{:.1}×</span></div>",
        st.n_circular, st.n_repeat, st.mean_depth
    );
    h.push_str("</div>");
    if !genome.is_empty() {
        h.push_str("<p style=\"color:var(--muted);font-size:13px\">Genome statistics computed with <a href=\"https://crates.io/crates/rustyomestats\">rustyomestats</a>; tables and figures are also in <code>stats/</code>.</p>");
    }
    h.push_str("<div class=\"grid2\">");
    let nx = nx_svg(&inp.contigs);
    if !nx.is_empty() {
        let _ = write!(h, "<figure>{nx}<figcaption>Cumulative length of the contigs, longest first; the dashed lines are the N50 and N90 levels.</figcaption></figure>");
    }
    let gd = gc_depth_svg(&inp.contigs);
    if !gd.is_empty() {
        let _ = write!(h, "<figure>{gd}<figcaption>Contigs by GC content and read depth; circle area follows contig length, orange marks circular contigs. Hover for details.</figcaption></figure>");
    }
    h.push_str("</div></section>\n");

    // rustyomestats figures.
    if !figures.is_empty() {
        h.push_str("<section><h2>Genome statistics figures</h2><div class=\"grid2\">");
        for (title, caption, png) in figures {
            let _ = write!(
                h,
                r#"<figure><h3>{}</h3><img alt="{}" src="data:image/png;base64,{}"><figcaption>{}</figcaption></figure>"#,
                esc(title),
                esc(title),
                base64(png),
                esc(caption)
            );
        }
        h.push_str("</div></section>\n");
    }

    // Contigs.
    let mut rows: Vec<&ContigRow> = inp.contigs.iter().collect();
    rows.sort_by(|a, b| b.len.cmp(&a.len).then(a.name.cmp(&b.name)));
    let _ = write!(
        h,
        "<section><h2>Contigs</h2>{}<table><thead><tr><th>Contig</th><th class=\"n\">Length (bp)</th><th class=\"n\">Depth</th><th class=\"n\">GC %</th><th>Topology</th><th>Repeat</th></tr></thead><tbody>",
        if rows.len() > TABLE_MAX {
            format!(
                "<p style=\"color:var(--muted)\">The {} longest of {} contigs; all are in <code>assembly_info.txt</code>.</p>",
                thousands(TABLE_MAX as u64),
                thousands(rows.len() as u64)
            )
        } else {
            String::new()
        }
    );
    for c in rows.iter().take(TABLE_MAX) {
        let _ = write!(
            h,
            "<tr><td>{}</td><td class=\"n\">{}</td><td class=\"n\">{:.1}×</td><td class=\"n\">{:.1}</td><td>{}</td><td>{}</td></tr>",
            esc(&c.name),
            thousands(c.len),
            c.depth,
            c.gc,
            if c.circular {
                "<span class=\"tag\">circular</span>"
            } else {
                "<span class=\"tag lin\">linear</span>"
            },
            if c.repeat { "yes" } else { "" }
        );
    }
    h.push_str("</tbody></table></section>\n");

    // Outputs.
    h.push_str("<section><h2>Outputs</h2><table><tbody>");
    for (f, d) in &inp.outputs {
        let _ = write!(
            h,
            "<tr><td><code>{}</code></td><td>{}</td></tr>",
            esc(f),
            esc(d)
        );
    }
    h.push_str("</tbody></table></section>\n");
    let _ = writeln!(
        h,
        "<footer>Generated by RustyFly {} · RAW Molecular Systems LLC · CC-BY-NC-4.0</footer></div></body></html>",
        crate::VERSION
    );
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_matches_rfc4648() {
        assert_eq!(base64(b""), "");
        assert_eq!(base64(b"f"), "Zg==");
        assert_eq!(base64(b"fo"), "Zm8=");
        assert_eq!(base64(b"foo"), "Zm9v");
        assert_eq!(base64(b"foobar"), "Zm9vYmFy");
    }

    #[test]
    fn formats() {
        assert_eq!(thousands(1234567), "1,234,567");
        assert_eq!(thousands(12), "12");
        assert_eq!(bp(4_641_652), "4.64 Mb");
        assert_eq!(duration(59.94), "59.9 s");
        assert_eq!(duration(3725.0), "1:02:05");
        assert_eq!(today().len(), 10);
    }

    /// The rustyomestats path: statistics CSVs and figures are written and
    /// embedded.
    #[cfg(feature = "report")]
    #[test]
    fn rustyomestats_statistics_and_figures() {
        let dir = std::env::temp_dir().join(format!("rustyfly_report_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("assembly.fasta");
        let mut s = 12345u64;
        let mut seq = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    s ^= s << 13;
                    s ^= s >> 7;
                    s ^= s << 17;
                    b"ACGT"[(s & 3) as usize]
                })
                .collect()
        };
        let (a, b) = (seq(20_000), seq(5_000));
        let text = format!(
            ">contig_1\n{}\n>contig_2\n{}\n",
            String::from_utf8_lossy(&a),
            String::from_utf8_lossy(&b)
        );
        std::fs::write(&fasta, text).unwrap();
        let (genome, figures, note) = genome_statistics(&fasta, &dir.join("stats"), 2);
        assert!(note.is_none(), "{note:?}");
        assert!(genome
            .iter()
            .any(|(m, v)| m == "total_bp" && v.starts_with("25000")));
        assert!(figures.len() >= 3);
        assert!(dir.join("stats").join("summary_stats.csv").exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn renders_without_statistics() {
        let stats = Stats {
            n_contigs: 2,
            total_len: 1500,
            largest: 1000,
            n50: 1000,
            n_circular: 1,
            n_repeat: 0,
            mean_depth: 20.0,
        };
        let inp = ReportInput {
            command: "rustyfly --pacbio-hifi r.fq -o out".into(),
            read_type: "pacbio-hifi",
            mode: "isolate",
            threads: 2,
            mem_limit_mb: 1000,
            inputs: &["r.fq".to_string()],
            reads: 10,
            read_bases: 10_000,
            filtered: 0,
            seconds: 1.5,
            peak_mb: 50,
            stats: &stats,
            contigs: vec![
                ContigRow::new("contig_1", &[b'G'; 1000], 25.0, true, false),
                ContigRow::new("contig_2", &[b'A'; 500], 10.0, false, false),
            ],
            outputs: vec![("assembly.fasta".into(), "contigs".into())],
        };
        let html = render(&inp, &[], &[], Some("note <x>"));
        assert!(html.starts_with("<!DOCTYPE html>"));
        assert!(html.contains("contig_1") && html.contains("note &lt;x&gt;"));
        assert!(html.contains("<svg"));
        assert!(html.trim_end().ends_with("</html>"));
    }
}
