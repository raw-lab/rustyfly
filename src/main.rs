//! `rustyfly` binary: everything lives in the library's [`rustyfly::cli`].

#![forbid(unsafe_code)]

fn main() {
    std::process::exit(rustyfly::cli::main());
}
