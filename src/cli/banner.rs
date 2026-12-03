//! The RustyFly ASCII banner shown in `--help` and `--version`.

/// Block-letter RustyFly banner with a small fly motif.
pub const BANNER: &str = r#"
   ____            _         _____ _
  |  _ \ _   _ ___| |_ _   _|  ___| |_   _
  | |_) | | | / __| __| | | | |_  | | | | |
  |  _ <| |_| \__ \ |_| |_| |  _| | | |_| |
  |_| \_\\__,_|___/\__|\__, |_|   |_|\__, |
                       |___/         |___/    >o)~
"#;

/// One-line description shown under the banner.
pub const TAGLINE: &str =
    "RustyFly — pure-Rust long-read assembler (isolates, metagenomes, metatranscriptomes) + strain phaser";

/// Print the banner and tagline to stderr (so stdout stays clean for data).
pub fn eprint_banner() {
    eprintln!("{}", BANNER);
    eprintln!("  {}", TAGLINE);
    eprintln!();
}
