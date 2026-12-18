use std::io::Write;
use std::time::Instant;

pub struct Timer { pub t0: Instant, pub marks: Vec<(String, f64)> }
impl Timer {
    pub fn new() -> Self { Timer { t0: Instant::now(), marks: Vec::new() } }
    pub fn mark(&mut self, name: &str) {
        let e = self.t0.elapsed().as_secs_f64();
        self.marks.push((name.to_string(), e));
        eprintln!("[qmfast {:6.2}s] {}", e, name);
    }
    pub fn total(&self) -> f64 { self.t0.elapsed().as_secs_f64() }
}

pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

pub fn jstr(s: &str) -> String { format!("\"{}\"", json_escape(s)) }

pub fn write_file(path: &str, content: &str) -> std::io::Result<()> {
    if let Some(parent) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut f = std::fs::File::create(path)?;
    f.write_all(content.as_bytes())?;
    Ok(())
}
